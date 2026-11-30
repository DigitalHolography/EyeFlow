"""Regression coverage for bounded fused and staged segment transforms."""

from __future__ import annotations

from unittest.mock import patch

import numpy as np
import pytest
from scipy import ndimage as ndi

from calculations.math.spatial_gradient import (
    GAUSSIAN_BLUR_RADIUS,
    UNSHARP_MASK_RADIUS,
)
from calculations.topology import AnnulusGeometry, BranchIdentityResult, SegmentTopology
from calculations.vessel_segments.sampling import (
    SegmentSamplingPlan,
    prepare_segment_chunks,
    resolve_segment_rotations,
)
from calculations.vessel_segments.sampling.transforms import (
    interpolate_segment_masks,
    interpolate_segments,
    resample_rotate_segment,
    rotate_segment_masks,
)
from calculations.vessel_segments.sampling import streaming, transforms
from pipelines.spatial_gradient_moment0.profiles import (
    _spatial_gradient_chain,
)


def _prepared(*, angle: float = 23.0, centerline_points: int = 9) -> SegmentSamplingPlan:
    side = 9
    mask = np.zeros((side, side), dtype=bool)
    mask[:, 3:6] = True
    centerline = np.zeros_like(mask)
    centerline[:centerline_points, 4] = True
    topology = SegmentTopology(
        optic_disc_center_xy=(4.0, 8.0),
        branches=BranchIdentityResult(
            mask.astype(np.int32),
            np.asarray([1], dtype=np.int32),
            centerline,
        ),
        annulus_masks=np.ones((1, side, side), dtype=bool),
        segment_masks=mask[None, None],
        segment_centers_xy=np.asarray([[[4.0, 4.0]]], dtype=np.float32),
        window_bounds_xyxy=np.asarray([[[0, side, 0, side]]], dtype=np.int32),
        optic_disc_mask=np.zeros((side, side), dtype=bool),
        ring_settings=AnnulusGeometry(0.0, 1.0, 1.0, 1),
    )
    rotations = np.asarray([[angle]], dtype=np.float32)
    interpolated = interpolate_segment_masks(topology.segment_masks)
    return SegmentSamplingPlan(
        native=topology,
        rotation_degrees=rotations,
        interpolated_masks=interpolated,
        rotated_masks=rotate_segment_masks(interpolated, rotations),
    )


def _assembled(chunks) -> np.ndarray:
    values = list(chunks)
    assert values
    assert {(item.ring_index, item.branch_index) for item in values} == {(0, 0)}
    return np.concatenate([np.asarray(item.rotated) for item in values], axis=0)


@pytest.mark.parametrize("frames,ceiling,workers,lengths", [
    (512, 406, 4, [256, 256]),
    (640, 406, 4, [320, 320]),
    (10, 4, 3, [3, 3, 4]),
    (11, 4, 3, [3, 4, 4]),
    (5, 2, 4, [1, 2, 2]),
    (17, 1, 4, [1] * 17),
    (4, 8, 4, [4]),
    (512, 406, 1, [406, 106]),
    (0, 1, 4, []),
])
def test_parallel_time_ranges_are_balanced_within_memory_ceiling(frames, ceiling, workers, lengths):
    prepared = _prepared()
    signal = np.broadcast_to(np.arange(frames, dtype=np.float32)[:, None, None], (frames, 9, 9))
    # Isolate temporal partitioning from transform cost and machine CPU limits.
    with (
        patch.object(streaming, "_bounded_chunk_plan", return_value=(workers, ceiling)),
        patch.object(streaming, "resample_rotate_segment", side_effect=lambda values, *a, **k: values),
    ):
        chunks = list(prepare_segment_chunks(signal, prepared))
    actual = [item.frame_slice.stop-item.frame_slice.start for item in chunks]
    assert actual == lengths
    assert all(0 < length <= ceiling for length in actual)
    assert sum(actual) == frames
    assert len(chunks) == (frames + ceiling - 1) // ceiling
    if workers > 1 and actual:
        assert max(actual)-min(actual) <= 1
    if chunks:
        assert chunks[0].frame_slice.start == 0
        assert chunks[-1].frame_slice.stop == frames
        assert all(a.frame_slice.stop == b.frame_slice.start for a, b in zip(chunks, chunks[1:]))
        np.testing.assert_array_equal(np.concatenate([item.rotated for item in chunks]), signal)


def test_device_chunk_planning_preserves_single_worker_ranges():
    options = dict(work_count=8, frame_count=31, native_side=9, output_side=128,
        component_count=1, working_memory_mb=8., temporal_halo=0, scratch_array_count=0,
        interpolated_array_count=1, rotated_array_count=2, requested_workers=4, keep_on_device=True)
    workers, ceiling = streaming._bounded_chunk_plan(**options)
    assert workers == 1
    signal = np.ones((31, 9, 9), dtype=np.float32)
    with (
        patch.object(streaming, "_bounded_chunk_plan", return_value=(workers, ceiling)),
        patch.object(streaming, "optional_cupy_backend", return_value=None),
        patch.object(streaming, "resample_rotate_segment", side_effect=lambda values, *a, **k: values),
    ):
        chunks = list(prepare_segment_chunks(signal, _prepared(), keep_on_device=True))
    assert [item.frame_slice.start for item in chunks] == list(range(0, 31, ceiling))


def test_segment_sampling_timing_excludes_time_between_chunk_requests():
    prepared = _prepared()
    signal = np.ones((4, 9, 9), dtype=np.float32)
    elapsed = 0.0

    def rotate(values, *_args, **_kwargs):
        nonlocal elapsed
        elapsed += 2.0
        return values

    with (
        patch.object(streaming, "perf_counter", side_effect=lambda: elapsed),
        patch.object(streaming, "_bounded_chunk_plan", return_value=(1, 2)),
        patch.object(streaming, "resample_rotate_segment", side_effect=rotate),
        patch.object(streaming.Logger, "log_perf") as log,
    ):
        for _ in prepare_segment_chunks(signal, prepared):
            elapsed += 20.0

    message = log.call_args.args[0]
    assert "consumer_wait=4.000s" in message
    assert "generator_suspended=40.000s" in message
    assert "worker_transform_with_sync=4.000s" in message


@pytest.mark.parametrize("mode", ["fused", "sequential", "staged"])
def test_balancing_preserves_masked_and_unmasked_frames_and_periodic_halo(mode):
    signal = np.random.default_rng(72).uniform(.5, 4., size=(17, 9, 9)).astype(np.float32)
    signal[:, 0, :] = np.nan
    signal[8, 4, 4] = np.nan
    options = dict(transform_mode=mode, include_masked_before_rotation=True)
    if mode == "staged":
        options.update(post_interpolation=_spatial_gradient_chain, temporal_halo=6,
                       scratch_array_count=7)
    prepared = _prepared(angle=-31.7)
    with patch.object(transforms, "optional_cupy_backend", return_value=None):
        # The serial path retains the original 7/7/3 split. The parallel path
        # uses 5/6/6, changing where periodic filtering context is needed.
        with patch.object(streaming, "_bounded_chunk_plan", return_value=(1, 7)):
            previous = list(prepare_segment_chunks(signal, prepared, **options))
        with patch.object(streaming, "_bounded_chunk_plan", return_value=(2, 7)):
            balanced = list(prepare_segment_chunks(signal, prepared, **options))
    assert [item.frame_slice.stop-item.frame_slice.start for item in balanced] == [5, 6, 6]
    for name in ("rotated", "rotated_masked"):
        actual = np.concatenate([getattr(item, name) for item in balanced])
        expected = np.concatenate([getattr(item, name) for item in previous])
        assert actual.dtype == expected.dtype == np.dtype(np.float32)
        np.testing.assert_array_equal(np.isnan(actual), np.isnan(expected))
        if mode == "staged":
            np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-5, equal_nan=True)
        else:
            np.testing.assert_array_equal(actual.view(np.uint32), expected.view(np.uint32))


def test_fused_chunks_match_one_chunk_across_budget_boundary() -> None:
    prepared = _prepared()
    rng = np.random.default_rng(90210)
    cube = rng.normal(size=(11, 9, 9)).astype(np.float32)
    cube[2, 1, 1] = np.nan
    whole = _assembled(
        prepare_segment_chunks(cube, prepared, working_memory_mb=64.0)
    )
    chunked = _assembled(
        prepare_segment_chunks(cube, prepared, working_memory_mb=0.30)
    )
    np.testing.assert_allclose(chunked, whole, rtol=1e-6, atol=1e-6, equal_nan=True)


def test_masked_companion_applies_mask_after_interpolation_before_rotation() -> None:
    prepared = _prepared()
    cube = np.arange(3 * 9 * 9, dtype=np.float32).reshape(3, 9, 9)
    chunks = list(
        prepare_segment_chunks(
            cube,
            prepared,
            working_memory_mb=64.0,
            include_masked_before_rotation=True,
        )
    )
    actual = np.concatenate(
        [np.asarray(chunk.rotated_masked) for chunk in chunks],
        axis=0,
    )
    interpolated = interpolate_segments(cube)
    interpolated[..., ~prepared.interpolated_masks[0, 0]] = np.nan
    expected = resample_rotate_segment(
        interpolated,
        float(prepared.rotation_degrees[0, 0]),
    )
    np.testing.assert_allclose(
        actual,
        expected,
        rtol=1e-6,
        atol=1e-6,
        equal_nan=True,
    )


@pytest.mark.parametrize("mode", ["fused", "staged"])
def test_cpu_masked_and_unmasked_chunks_match_original_nd_affine(mode):
    prepared = _prepared(angle=-31.7)
    cube = np.random.default_rng(91).normal(size=(11, 9, 9)).astype(np.float32)
    cube[:, 0, :] = np.nan
    cube[3, 4, 4] = np.nan
    options = dict(
        working_memory_mb=7.0,
        include_masked_before_rotation=True,
        transform_mode=mode,
    )
    if mode == "staged":
        options.update(post_interpolation=_spatial_gradient_chain, temporal_halo=6,
                       scratch_array_count=7)

    def original_affine(values, matrix, offset, output_shape):
        return ndi.affine_transform(
            values, matrix, offset, output_shape=output_shape,
            order=1, mode="grid-constant", cval=0.0, prefilter=False,
        )

    with patch.object(transforms, "optional_cupy_backend", return_value=None):
        with patch.object(transforms, "_affine_transform_cpu", side_effect=original_affine):
            expected = list(prepare_segment_chunks(cube, prepared, **options))
        actual = list(prepare_segment_chunks(cube, prepared, **options))
    assert len(actual) == len(expected)
    for item, reference in zip(actual, expected):
        assert item[:3] == reference[:3]
        for name in ("rotated", "rotated_masked"):
            values, previous = getattr(item, name), getattr(reference, name)
            assert values.dtype == previous.dtype == np.dtype(np.float32)
            np.testing.assert_array_equal(values.view(np.uint32), previous.view(np.uint32))


@pytest.mark.parametrize("frame_count", [5, 17])
def test_staged_gradient_chunks_match_whole_recording(frame_count: int) -> None:
    prepared = _prepared()
    rng = np.random.default_rng(frame_count)
    cube = rng.uniform(0.5, 4.0, size=(frame_count, 9, 9)).astype(np.float32)
    cube[frame_count // 2, 4, 4] = np.nan
    whole = _assembled(
        prepare_segment_chunks(
            cube,
            prepared,
            working_memory_mb=64.0,
            transform_mode="staged",
            post_interpolation=_spatial_gradient_chain,
            temporal_halo=6,
            scratch_array_count=7,
        )
    )
    chunked = _assembled(
        prepare_segment_chunks(
            cube,
            prepared,
            working_memory_mb=7.0 if frame_count > 6 else 3.0,
            transform_mode="staged",
            post_interpolation=_spatial_gradient_chain,
            temporal_halo=6,
            scratch_array_count=7,
        )
    )
    np.testing.assert_allclose(chunked, whole, rtol=1e-5, atol=1e-5, equal_nan=True)


def test_staged_gradient_rejects_budget_below_one_frame_context() -> None:
    with pytest.raises(MemoryError, match="one output frame"):
        list(
            prepare_segment_chunks(
                np.ones((17, 9, 9), dtype=np.float32),
                _prepared(),
                working_memory_mb=1.0,
                transform_mode="staged",
                post_interpolation=_spatial_gradient_chain,
                temporal_halo=6,
                scratch_array_count=7,
            )
        )


def test_image_projection_fallback_resolves_once_and_zero_reference_does_not() -> None:
    prepared = _prepared(angle=np.nan, centerline_points=1)
    reference = np.zeros((4, 9, 9), dtype=np.float32)
    reference[:, :, 3:6] = 3.0
    resolved = resolve_segment_rotations(prepared, reference)
    assert np.isfinite(resolved.rotation_degrees[0, 0])
    assert resolve_segment_rotations(resolved, reference) is resolved
    unresolved = resolve_segment_rotations(prepared, np.zeros_like(reference))
    assert np.isnan(unresolved.rotation_degrees[0, 0])


def test_documented_imagej_radii_are_authoritative() -> None:
    assert GAUSSIAN_BLUR_RADIUS == 6.0
    assert UNSHARP_MASK_RADIUS == 8.0


def test_spatial_gradient_chain_has_the_exact_scientific_order() -> None:
    calls: list[str] = []

    def record(name):
        def operation(values, *args, **kwargs):
            calls.append(name)
            return values

        return operation

    module = "pipelines.spatial_gradient_moment0.profiles"
    with (
        patch(
            f"{module}.centered_sliding_window",
            side_effect=record("moving_average"),
        ),
        patch(f"{module}.sobel_spatial_gradient", side_effect=record("sobel")),
        patch(f"{module}.gaussian2d_blur", side_effect=record("gaussian_6")),
        patch(f"{module}.unsharpen", side_effect=record("unsharp_8_weight_0.6")),
    ):
        _spatial_gradient_chain(np.ones((3, 5, 5), dtype=np.float32))

    assert calls == [
        "moving_average",
        "sobel",
        "gaussian_6",
        "unsharp_8_weight_0.6",
        "moving_average",
    ]


def test_skipping_longitudinal_velocity_preserves_other_measurements() -> None:
    from calculations.topology import OpticDisc
    from calculations.vessel_segments.measurement import (
        SegmentMeasurementSettings,
        analyze_segment_profiles,
    )
    from pipelines.velocity_analysis.analysis.segments import (
        analyze_velocity_segment_profiles,
    )

    prepared = _prepared()
    vessel = prepared.native.branches.labels > 0
    optic_disc = OpticDisc(None, (4.0, 8.0), 2.0, 2.0)
    rings = prepared.native.ring_settings
    signal = np.arange(3 * 9 * 9, dtype=np.float32).reshape(3, 9, 9)
    signal[1, 2:4, 3:5] = np.nan
    args = (
        signal, {"artery": vessel}, optic_disc, rings,
        SegmentMeasurementSettings(0.01),
    )
    kwargs = {"prepared_topologies": {"artery": prepared}}
    full = analyze_velocity_segment_profiles(
        *args, **kwargs, retain_velocity_maps=True,
    )["artery"].profile
    assert np.count_nonzero(prepared.valid_segments) > 0
    assert full.longitudinal is not None
    with patch(
        "calculations.vessel_segments.measurement.accumulator.longitudinal_profiles",
        side_effect=AssertionError("Unused longitudinal reduction was executed"),
    ) as reduce:
        skipped = analyze_velocity_segment_profiles(
            *args, **kwargs, retain_velocity_maps=True,
            compute_longitudinal_profiles=False,
        )["artery"].profile
    reduce.assert_not_called()
    assert skipped.longitudinal is None
    with pytest.raises(RuntimeError, match="not requested"):
        skipped.profile("longitudinal", masked=True)
    np.testing.assert_array_equal(skipped.segment_signal, full.segment_signal)
    for name in ("transverse", "mean_images"):
        for masked in (False, True):
            np.testing.assert_array_equal(
                getattr(skipped, name).select(masked=masked),
                getattr(full, name).select(masked=masked),
            )
    np.testing.assert_array_equal(skipped.maps.values, full.maps.values)

    # Gradient callers retain the shared engine's longitudinal default.
    generic = analyze_segment_profiles(*args, **kwargs)["artery"]
    for masked in (False, True):
        np.testing.assert_array_equal(
            generic.profile("longitudinal", masked=masked),
            full.profile("longitudinal", masked=masked),
        )


def test_skipping_transverse_profiles_retains_only_the_signal_reduction() -> None:
    from calculations.vessel_segments.measurement.accumulator import (
        SegmentProfileAccumulator,
    )
    from calculations.vessel_segments.profiles.reductions import transverse_profiles
    from calculations.vessel_segments.sampling.models import SampledSegmentChunk

    prepared = _prepared()
    side = prepared.profile_side_pixels
    rotated = np.arange(2 * side * side, dtype=np.float32).reshape(2, side, side)
    mask = prepared.rotated_masks[0, 0]
    rotated_masked = np.where(mask[None], rotated, np.nan).astype(np.float32)
    accumulator = SegmentProfileAccumulator(
        prepared,
        frame_count=2,
        retain_segment_maps=False,
        compute_transverse_profiles=False,
        compute_longitudinal_profiles=False,
    )
    segment = SampledSegmentChunk(
        0,
        0,
        slice(0, 2),
        rotated,
        rotated_masked,
    )
    with patch(
        "calculations.vessel_segments.measurement.accumulator.transverse_profiles",
        wraps=transverse_profiles,
    ) as reduction:
        accumulator.add_chunk(segment, mask)
    # The one remaining reduction defines the scalar segment signal. The
    # unmasked and output-profile reductions are both omitted.
    reduction.assert_called_once()
    result = accumulator.finish(sample_spacing_mm=0.01)
    assert result.transverse is None
    assert result.longitudinal is None
    with pytest.raises(RuntimeError, match="Transverse profiles were not requested"):
        result.profile("transverse", masked=True)
    assert np.all(np.isfinite(result.segment_signal[0, 0]))

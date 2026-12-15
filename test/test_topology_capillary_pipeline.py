"""DV alignment, topology ownership, and persisted capillary analysis zones."""

from app_settings import UserSettings

import json
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import numpy as np
import pytest
from PIL import Image

from input_output.readers.h5 import PipelineInputSource, RawH5SourceReader
from input_output.writers.h5_output import PipelineH5Output
from input_output.schema import EyeFlowOutputPaths
from input_output.schema.doppler_view import (
    DV_CHOROID_VESSEL_MASK_PATH,
    DV_RETINAL_VESSEL_LOGITS_PATH,
)
from pipeline_engine import PipelineDAG
from pipeline_engine.context import PipelineInputs, PipelineState
from pipelines import load_pipeline_catalog
from pipelines.topology_core.runner import capillary_zones
from pipeline_engine import PipelineDescriptor, run_pipelines_to_output
from pipeline_engine.execution.runtime import PipelineRunError
from pipeline_engine.resources import ResourceBudget
from input_output.runs.layout import HoloRunLayout
from input_output.output_manager import OutputManager


pytestmark = pytest.mark.usefixtures("inline_output_service")
from pathlib import Path
from pipelines.low_freq_spectra.spectrograms import preprocess_spectrograms


@pytest.fixture
def source_pair(tmp_path, request):
    shape = getattr(request, "param", (41, 61))
    with (
        h5py.File(tmp_path / "hd.h5", "w") as hd,
        h5py.File(tmp_path / "dv.h5", "w") as dv,
    ):
        hd.create_dataset("moment0", data=np.ones((2, *shape), dtype=np.float32))
        hd.create_dataset("moment2", data=np.ones((2, *shape), dtype=np.float32))
        hd.create_dataset(
            "HD_parameters",
            data=json.dumps({
                "pixel_pitch": [0.0002, 0.0002],
                "sampling_freq": 20,
                "batch_stride": 1,
            }),
        )
        dv.create_dataset("segmentation/Retina/artery_mask", data=np.zeros(shape, bool))
        dv.create_dataset("segmentation/Retina/vein_mask", data=np.zeros(shape, bool))
        yield hd, dv


def _ctx(hd, dv):
    return SimpleNamespace(
        inputs=PipelineInputs(
            hd=PipelineInputSource(RawH5SourceReader(h5file=hd, label="HD"), {}),
            dv=PipelineInputSource(RawH5SourceReader(h5file=dv, label="DV"), {}),
        ),
        state=PipelineState(),
        options_for=lambda _pipeline: frozenset(),
        attrs={},
        require_inputs=lambda *slots: None,
    )


def _run_topology(ctx):
    hd, dv = ctx.inputs.hd.h5.h5file, ctx.inputs.dv.h5.h5file
    hd.flush()
    dv.flush()
    descriptors, _ = load_pipeline_catalog()
    topology = replace(
        next(item for item in descriptors if item.name == "topology_core"),
        execution_mode="coordinator",  # These formula tests hold writable fixtures open.
    )
    def observe(managed):
        for key, value in managed.state.raw.items():
            ctx.state.set(key, value)
    observer = PipelineDescriptor("observe", "observe", True, dag_requires=("prepared_topology",),
        pipeline_factory=lambda: SimpleNamespace(name="observe", run=observe))
    manager = OutputManager(HoloRunLayout.from_holo(Path(hd.filename).with_suffix(".holo")))
    output = run_pipelines_to_output(output_manager=manager, pipelines=[topology, observer],
        holodoppler_h5=Path(hd.filename), dopplerview_h5=Path(dv.filename), settings=UserSettings(values={'copy_hd_passthrough': False}))
    metrics = {}
    with h5py.File(output) as file:
        file.visititems(lambda name, node: metrics.update({name: (node[()], dict(node.attrs))})
                        if isinstance(node, h5py.Dataset) else None)
    return metrics


def _write_capillary_sources(dv, shape):
    logits = np.full(shape, -2.0, dtype=np.float32)
    logits[20, 12] = 0.25  # Above threshold, separated from the other samples.
    logits[20, 16] = 0.0
    logits[20, 20] = 0.075
    logits[20, 28] = 0.1
    logits[20, 36] = np.nextafter(np.float32(0.1), np.float32(np.inf))
    choroid = np.zeros(shape, dtype=np.int32)
    choroid[30, 30] = 7
    disc = np.zeros(shape, dtype=np.uint8)
    disc[12, 34] = 255
    dv.create_dataset(DV_RETINAL_VESSEL_LOGITS_PATH, data=logits)
    dv.create_dataset(DV_CHOROID_VESSEL_MASK_PATH, data=choroid)
    dv.create_dataset("segmentation/OpticDisc/mask", data=disc)
    return logits, choroid, disc


def _reference_zones(retinal, choroid, optic_disc):
    # Build the expected exclusion by stamping each vessel's 7x7 neighborhood,
    # independently of the production morphology implementation.
    ny, nx = retinal.shape
    excluded = optic_disc.copy()
    for y, x in zip(*np.nonzero(retinal | choroid)):
        excluded[max(0, y - 3):min(ny, y + 4), max(0, x - 3):min(nx, x + 4)] = True
    y, x = np.ogrid[:ny, :nx]
    cutoff = (x - nx / 2.0) ** 2 + (y - ny / 2.0) ** 2 <= (0.4 * nx) ** 2
    return cutoff & ~excluded


@pytest.mark.parametrize("source_pair", [(41, 61), (61, 61)], indirect=True)
def test_dv_logits_read_yx_and_publish_gap_exclusion_with_one_y_flip(source_pair, tmp_path):
    hd, dv = source_pair
    height, width = hd["moment0"].shape[-2:]
    # This asymmetric vessel position distinguishes transpose and Y inversion,
    # including the square case where dimensions cannot reveal axis mistakes.
    vessel_y, vessel_x = 15, 35
    logits = np.full((height, width), -2, dtype=np.float32)
    logits[vessel_y, vessel_x] = 0.25
    dv.create_dataset(DV_RETINAL_VESSEL_LOGITS_PATH, data=logits)
    dv.create_dataset(DV_CHOROID_VESSEL_MASK_PATH, data=np.zeros_like(logits))
    ctx = _ctx(hd, dv)
    native = ctx.inputs.dv.as_dopplerview().retinal_vessel_mask()
    np.testing.assert_array_equal(native, logits > 0.1)
    assert native[vessel_y, vessel_x]
    assert not native[vessel_x, vessel_y]
    assert not native[height - 1 - vessel_y, vessel_x]

    metrics = _run_topology(ctx)
    schema = EyeFlowOutputPaths.active()
    with h5py.File(tmp_path / "out.h5", "w") as output:
        PipelineH5Output(output).write_many(metrics)
        gaps = output[schema.segmentation.gaps]
        assert gaps.shape == (width, height)
        # Native (y=15, x=35) becomes EF (x=35, y=height-1-15).
        assert not gaps[vessel_x, height - 1 - vessel_y]
        assert gaps[vessel_x, vessel_y]  # A second/missing flip would exclude here.
        assert gaps[vessel_y, height - 1 - vessel_x]  # A transpose would exclude here.


@pytest.mark.parametrize("swapped", [False, True])
def test_publishes_cutoff_gaps_with_dilated_vessels_and_aligns_all_sources(source_pair, tmp_path, swapped):
    hd, dv = source_pair
    native_shape = hd["moment0"].shape[-2:]
    dv_shape = native_shape[::-1] if swapped else native_shape
    if swapped:
        for name in ("artery_mask", "vein_mask"):
            path = f"segmentation/Retina/{name}"
            del dv[path]
            dv.create_dataset(path, data=np.zeros(dv_shape, bool))
    logits, choroid, disc = _write_capillary_sources(dv, dv_shape)
    retinal, choroid, disc = logits > 0.1, choroid != 0, disc != 0
    if swapped:
        retinal, choroid, disc = retinal.T, choroid.T, disc.T
    expected = _reference_zones(retinal, choroid, disc)
    below, equal, above = [(x, 20) if swapped else (20, x) for x in (20, 28, 36)]
    assert expected[below]  # Positive logits below the threshold are included.
    assert expected[equal]  # Exactly 0.1 is included (strict greater-than).
    assert not expected[above]  # The next representable value above 0.1 is excluded.

    ctx = _ctx(hd, dv)
    metrics = _run_topology(ctx)
    np.testing.assert_array_equal(capillary_zones(ctx), expected)
    assert not capillary_zones(ctx).flags.writeable
    path = EyeFlowOutputPaths.active().segmentation.gaps
    assert path == "ImageFeatures/Gaps/Mask"
    with h5py.File(tmp_path / "out.h5", "w") as output:
        PipelineH5Output(output).write_many(metrics)
        assert "ImageFeatures/Capillary" not in output
        dataset = output[path]
        np.testing.assert_array_equal(dataset[:], np.flip(expected, axis=0).T)
        assert dataset.dtype == np.uint8
        assert set(np.unique(dataset[:])) == {0, 1}
        assert dataset.attrs["original_class"] == "bool"
        assert list(dataset.attrs["dimDesc"]) == ["x", "y"]
        assert dataset.attrs["image_origin"] == "lower_left"
        assert dataset.attrs["legacy_fallback"]
        np.testing.assert_array_equal(
            dataset[:], output[EyeFlowOutputPaths.active().segmentation.gaps_legacy][:],
        )
        assert "ImageFeatures/Gaps/value" not in output
        assert EyeFlowOutputPaths.active().segmentation.gaps_from_m0ff not in output
        dataset = output[EyeFlowOutputPaths.active().segmentation.gaps_legacy]
        assert dataset.attrs["retinal_vessel_binarization"] == "logits > 0.1"
        assert dataset.attrs["cutoff_disc_diameter_width_fraction"] == 0.8
        assert dataset.attrs["cutoff_disc_diameter_pixels"] == pytest.approx(0.8 * native_shape[1])
        assert dataset.attrs["vessel_dilation_radius_pixels"] == 3
        assert dataset.attrs["vessel_dilation_iterations"] == 1
        assert dataset.attrs["vessel_dilation_footprint"] == "7x7_square"
        assert dataset.attrs["vessel_dilation_distance_metric"] == "chebyshev"
        assert dataset.attrs["vessel_dilation_applies_to"] == "retinal_and_choroid_vessels_only"
        assert dataset.attrs["optic_disc_mask_source"] == "dopplerview_segmentation"


@pytest.mark.parametrize("geometry_only", [False, True])
def test_gap_and_segmentation_outputs_use_the_same_disc_without_a_dv_mask(
    source_pair, geometry_only
):
    hd, dv = source_pair
    shape = hd["moment0"].shape[-2:]
    dv.create_dataset(DV_RETINAL_VESSEL_LOGITS_PATH, data=np.zeros(shape))
    dv.create_dataset(DV_CHOROID_VESSEL_MASK_PATH, data=np.zeros(shape))
    if geometry_only:
        dv.create_dataset("segmentation/OpticDisc/center", data=[16.0, 18.0])
        dv.create_dataset("segmentation/OpticDisc/width", data=2.0)
        dv.create_dataset("segmentation/OpticDisc/height", data=4.0)
    y, x = np.ogrid[: shape[0], : shape[1]]
    distance_squared = (x - shape[1] / 2.0) ** 2 + (y - shape[0] / 2.0) ** 2
    if geometry_only:
        expected_disc = (x - 16.0) ** 2 + ((y - 18.0) / 2.0) ** 2 <= 1.0
    else:
        expected_disc = distance_squared <= (1.921 / 0.2 / 2) ** 2
    expected_gaps = (distance_squared <= (0.4 * shape[1]) ** 2) & ~expected_disc
    ctx = _ctx(hd, dv)

    metrics = _run_topology(ctx)

    paths = EyeFlowOutputPaths.active().segmentation
    np.testing.assert_array_equal(capillary_zones(ctx), expected_gaps)
    disc_mask, disc_attrs = metrics[paths.optic_disc.mask]
    np.testing.assert_array_equal(disc_mask, np.flip(expected_disc, axis=0).T)
    for path in (paths.gaps_legacy, paths.gaps):
        gap_mask, gap_attrs = metrics[path]
        np.testing.assert_array_equal(gap_mask, np.flip(expected_gaps, axis=0).T)
        assert gap_attrs["optic_disc_mask_source"] == disc_attrs["source"]
        if geometry_only:
            assert disc_attrs["source"] == "reconstructed_from_dopplerview_center_width_height"
            assert "optic_disc_fallback_diameter_mm" not in gap_attrs
        else:
            assert gap_attrs["optic_disc_fallback_diameter_mm"] == 1.921
    pitch_m, pitch_attrs = metrics[paths.pixel_pitch_m]
    if geometry_only:
        assert pitch_m == pytest.approx(1.921e-3 / 4.0)
        assert pitch_attrs["source"] == "DopplerView optic-disc height"
        assert pitch_attrs["optic_disc_reference_height_mm"] == 1.921
        assert pitch_attrs["optic_disc_height_pixels"] == 4.0
    else:
        assert pitch_m == pytest.approx(0.0002)
        assert pitch_attrs["source"] == "Holodoppler HD_parameters.pixel_pitch"


@pytest.mark.parametrize("missing", ["retinal", "choroid", "both"])
def test_missing_vessel_sources_omit_mask_and_warn_without_losing_topology(source_pair, missing):
    hd, dv = source_pair
    shape = hd["moment0"].shape[-2:]
    if missing != "retinal" and missing != "both":
        dv.create_dataset(DV_RETINAL_VESSEL_LOGITS_PATH, data=np.zeros(shape))
    if missing != "choroid" and missing != "both":
        dv.create_dataset(DV_CHOROID_VESSEL_MASK_PATH, data=np.zeros(shape))
    ctx = _ctx(hd, dv)
    with patch("pipelines.topology_core.runner.Logger.log_warning") as warning:
        metrics = _run_topology(ctx)
    path = EyeFlowOutputPaths.active().segmentation.gaps
    assert path not in metrics
    assert EyeFlowOutputPaths.active().segmentation.artery.mask in metrics
    assert any("Omitting legacy capillary analysis zones" in call.args[0] for call in warning.call_args_list)
    assert any("moment0ff/M0FF is missing" in call.args[0] for call in warning.call_args_list)
    with pytest.raises(RuntimeError, match="unavailable"):
        capillary_zones(ctx)


@pytest.mark.parametrize("path", [DV_RETINAL_VESSEL_LOGITS_PATH, DV_CHOROID_VESSEL_MASK_PATH])
@pytest.mark.parametrize("defect", ["shape", "rank", "nan", "string"])
def test_invalid_capillary_inputs_fail_at_the_source_boundary(source_pair, path, defect):
    hd, dv = source_pair
    shape = hd["moment0"].shape[-2:]
    values = {
        "shape": np.zeros((4, 5)),
        "rank": np.zeros((1, *shape)),
        "nan": np.full(shape, np.nan),
        "string": np.full(shape, b"mask"),
    }[defect]
    dv.create_dataset(path, data=values)
    with pytest.raises(PipelineRunError, match="shape|2-D|finite|numeric"):
        _run_topology(_ctx(hd, dv))


def test_capillary_zones_are_owned_by_existing_hidden_topology_pipeline():
    available, missing = load_pipeline_catalog()
    assert "topology_core" not in {item.name for item in missing}
    descriptors = {item.name: item for item in available}
    assert "capillary_analysis_zones" in descriptors["topology_core"].dag_produces
    assert not any(item.name.startswith("capillary") for item in [*available, *missing])
    assert "topology_core" in PipelineDAG(available).dependencies_of("velocity_analysis")


def test_velocity_starts_with_topology_in_a_worker_and_analysis_waits_for_both(
    source_pair: tuple[h5py.File, h5py.File],
) -> None:
    hd, dv = source_pair
    hd_path, dv_path = Path(hd.filename), Path(dv.filename)
    _write_capillary_sources(dv, hd["moment0"].shape[-2:])
    dv["segmentation/Retina/artery_mask"][15:18, 8:26] = True
    dv["segmentation/Retina/vein_mask"][24:27, 38:56] = True
    hd.close()
    dv.close()

    available, _ = load_pipeline_catalog()
    plan = PipelineDAG(available).resolve_targets(["velocity_analysis"])
    manager = OutputManager(HoloRunLayout.from_holo(hd_path.with_suffix(".holo")))
    events: list[tuple[str, str]] = []
    settings = UserSettings(values={
        "copy_hd_passthrough": False,
        "velocity_estimation_method": "doppler_moments",
    })
    with ResourceBudget(cpu_threads=4, memory_bytes=1024 * 2**20).activate():
        output = run_pipelines_to_output(
            output_manager=manager,
            pipelines=plan.descriptors,
            holodoppler_h5=hd_path,
            dopplerview_h5=dv_path,
            settings=settings,
            on_pipeline_start=lambda name, *_: events.append(("start", name)),
            on_pipeline_success=lambda name: events.append(("success", name)),
        )

    velocity_start = events.index(("start", "velocity"))
    analysis_start = events.index(("start", "velocity_analysis"))
    assert events.index(("start", "topology_core")) < velocity_start
    assert velocity_start < events.index(("success", "topology_core")) < analysis_start
    assert events.index(("success", "velocity")) < analysis_start
    with h5py.File(output) as file:
        assert EyeFlowOutputPaths.active().segmentation.gaps in file
        status = json.loads(file.attrs["pipeline_status"])
        assert status["variants"]["doppler_moments"]["velocity_analysis"] == "succeeded"
        timings = json.loads(file.attrs["stage_timings"])
        assert timings["topology_core"]["inputs"]["process_id"] != timings["velocity"]["inputs"]["process_id"]


@pytest.mark.parametrize("source_name", ["moment0ff", "M0FF"])
@pytest.mark.parametrize("with_legacy", [False, True])
def test_m0ff_vessel_union_gap_intersection_persistence_and_spectral_consumer(
    source_pair, tmp_path, source_name, with_legacy,
):
    hd, dv = source_pair
    shape = hd["moment0"].shape[-2:]
    if with_legacy:
        _write_capillary_sources(dv, shape)
    image = np.full(shape, 2, dtype=np.float32)
    image[-12:, -15:] = 100
    hd.create_dataset(source_name, data=np.stack([image, image, image]))
    ctx = _ctx(hd, dv)
    metrics = _run_topology(ctx)
    paths = EyeFlowOutputPaths.active()
    segmentation = paths.segmentation
    combined = capillary_zones(ctx)
    assert not combined.flags.writeable
    assert not combined[0, 0]  # The OR must not reintroduce outer-disc pixels.
    y, x = np.indices(shape)
    if with_legacy:
        disc = np.zeros(shape, dtype=bool)
        disc[12, 34] = True
        disc_y, disc_x = 12, 34
    else:
        disc = ((x - shape[1] / 2) ** 2 + (y - shape[0] / 2) ** 2) <= (1.921 / 0.2 / 2) ** 2
        disc_y, disc_x = shape[0] // 2, shape[1] // 2
    assert not combined[disc_y, disc_x]
    allowed = _reference_zones(np.zeros(shape, bool), np.zeros(shape, bool), disc)
    saved_allowed = np.flip(allowed, axis=0).T
    with h5py.File(tmp_path / "out.h5", "w") as output:
        PipelineH5Output(output).write_many(metrics)
        new = output[segmentation.gaps_from_m0ff][:].astype(bool)
        saved = output[segmentation.gaps][:].astype(bool)
        assert new[0, shape[0] - 1]  # The intensity mask itself has no disc constraints.
        assert new[disc_x, shape[0] - 1 - disc_y]
        if with_legacy:
            legacy = output[segmentation.gaps_legacy][:].astype(bool)
            assert np.any(new & ~legacy)
            assert np.any(legacy & ~new)
            np.testing.assert_array_equal(saved, (legacy & new) & saved_allowed)
            assert np.any(saved_allowed & new & ~legacy)
            assert np.any(saved_allowed & legacy & ~new)
            assert saved.sum() < legacy.sum()
            assert saved.sum() < (new & saved_allowed).sum()
            assert not np.any(saved & ~legacy)
            assert not np.any(saved & ~new)
        else:
            assert segmentation.gaps_legacy not in output
            np.testing.assert_array_equal(saved, new & saved_allowed)
        np.testing.assert_array_equal(saved, np.flip(combined, axis=0).T)
        assert "ImageFeatures/Gaps/value" not in output
        attrs = output[segmentation.gaps_from_m0ff].attrs
        assert attrs["source_path"] == f"/{source_name}"
        assert attrs["image_origin"] == "lower_left"
        assert attrs["dilation_radius_pixels"] == 3
        assert attrs["dilation_applies_to"] == "bright_vessels"
        assert attrs["dilation_footprint"] == "7x7_square"
        assert not output[segmentation.gaps].attrs["legacy_fallback"]
        assert output[segmentation.gaps].attrs["combination_operation"] == "OR"
        assert output[segmentation.gaps].attrs["equivalent_gap_operation"] == "AND"
        assert output[segmentation.gaps].attrs["cutoff_disc_diameter_width_fraction"] == 0.8

    frame = np.arange(np.prod(shape), dtype=np.float32).reshape(shape)
    spectra = frame[None, None]
    power, attrs = preprocess_spectrograms(spectra, combined)[paths.spectrograms_masked]
    assert power[0, 0] == np.median(frame[combined])
    assert attrs["mask_source_path"] == "/ImageFeatures/Gaps/Mask"


def test_m0ff_shape_must_match_native_hd_axes(source_pair):
    hd, dv = source_pair
    shape = hd["moment0"].shape[-2:]
    hd.create_dataset("moment0ff", data=np.ones((2, *shape[::-1])))
    with pytest.raises(PipelineRunError, match="moment0ff spatial shape"):
        _run_topology(_ctx(hd, dv))


def test_shared_topology_exports_vessel_neighborhoods_without_velocity(source_pair):
    hd, dv = source_pair
    artery = np.zeros(hd["moment0"].shape[-2:], dtype=bool)
    artery[:6, 12:19] = True
    dv["segmentation/Retina/artery_mask"][:] = artery
    vein = np.zeros_like(artery)
    vein[12:19, 40:48] = True
    dv["segmentation/Retina/vein_mask"][:] = vein
    disc = np.zeros_like(artery)
    disc[19:24, 28:33] = True
    dv.create_dataset("segmentation/OpticDisc/mask", data=disc)

    # A two-pixel disk rounds the bottom corners and treats the top edge as background.
    outer = np.zeros_like(artery)
    outer[:8, 12:19] = True
    outer[:7, 11:20] = True
    outer[:6, 10:21] = True
    outer ^= artery
    inner = artery.copy()
    inner[2:4, 14:17] = False
    vein_outer = np.zeros_like(vein)
    vein_outer[10:21, 40:48] = True
    vein_outer[11:20, 39:49] = True
    vein_outer[12:19, 38:50] = True
    vein_outer ^= vein
    vein_inner = vein.copy()
    vein_inner[14:17, 42:46] = False

    metrics = _run_topology(_ctx(hd, dv))
    layout = HoloRunLayout.from_holo(Path(hd.filename).with_suffix(".holo"))
    for dataset_name, expected in (
        ("OuterNeighborhood", outer),
        ("InnerNeighborhood", inner),
    ):
        pixels, attrs = metrics[f"ImageFeatures/Artery/Mask/{dataset_name}"]
        np.testing.assert_array_equal(pixels, expected[::-1].T)
        assert pixels.dtype == np.uint8
        assert attrs["original_class"] == "bool"
        assert list(attrs["dimDesc"]) == ["x", "y"]
        assert attrs["image_origin"] == "lower_left"
        assert attrs["radius_pixels"] == 2
    pixels, attrs = metrics["ImageFeatures/Vein/Mask/InnerNeighborhood"]
    np.testing.assert_array_equal(pixels, vein_inner[::-1].T)
    assert pixels.dtype == np.uint8
    assert list(attrs["dimDesc"]) == ["x", "y"]
    assert attrs["source"] == "/ImageFeatures/Vein/Mask/value"

    masks_dir = layout.ef_dir / "png" / "masks"
    expected_pngs = {
        f"{layout.stem}_outer_neighborhood_artery.png": outer,
        f"{layout.stem}_inner_neighborhood_artery.png": inner,
        f"{layout.stem}_outer_neighborhood_vein.png": vein_outer,
        f"{layout.stem}_inner_neighborhood_vein.png": vein_inner,
    }
    assert {png.name for png in masks_dir.glob("*.png")} == expected_pngs.keys()
    for filename, expected in expected_pngs.items():
        with Image.open(masks_dir / filename) as image:
            np.testing.assert_array_equal(np.asarray(image), expected.astype(np.uint8) * 255)


@pytest.mark.parametrize("empty", [False, True])
def test_shared_topology_publishes_gap_support_without_running_spectral_analysis(
    source_pair, tmp_path, empty,
):
    hd, dv = source_pair
    shape = hd["moment0"].shape[-2:]
    logits = np.ones(shape) if empty else np.zeros(shape)
    dv.create_dataset(DV_RETINAL_VESSEL_LOGITS_PATH, data=logits)
    dv.create_dataset(DV_CHOROID_VESSEL_MASK_PATH, data=np.zeros(shape))
    yy, xx = np.indices(shape)
    frame = (100 * yy + xx).astype(np.float32)
    hd.create_dataset("spectrograms", data=np.stack([
        np.stack([frame, frame + 5]), np.stack([frame + 10, frame + 15]),
    ]))
    metrics = _run_topology(_ctx(hd, dv))
    schema = EyeFlowOutputPaths.active()
    with h5py.File(tmp_path / "out.h5", "w") as output:
        PipelineH5Output(output).write_many(metrics)
        assert schema.segmentation.artery.mask in output
        assert schema.segmentation.gaps in output
        assert schema.spectrograms_masked not in output
        assert bool(np.any(output[schema.segmentation.gaps][:])) is not empty

"""Tests for selectable velocity-analysis product groups."""

from __future__ import annotations

import unittest
from contextlib import nullcontext
from types import SimpleNamespace
from unittest.mock import Mock, patch

import h5py
import numpy as np
import pytest

from input_output.output_manager import OutputManager
from input_output.readers.h5 import RawH5SourceReader
from input_output.runs.layout import HoloRunLayout
from input_output.schema import HolodopplerSource
from pipeline_engine.planning.base import PIPELINE_REGISTRY
from pipelines import load_pipeline_catalog
from pipelines.topology_core.outputs import VesselNeighborhoods
from pipelines.velocity_analysis import runner as analysis_builder
from pipelines.velocity_analysis.artifacts.figures import export, flow_maps, frequency_maps, signals
from pipelines.velocity_analysis.artifacts.figures.common import PulseFigureContext


class _State:
    def __init__(self, values=None):
        self.values = dict(values or {})

    def get(self, key, default=None):
        return self.values.get(key, default)

    def set(self, key, value):
        self.values[key] = value


def _unpublished_output():
    return SimpleNamespace(available=False,
        h5=SimpleNamespace(build_arrays=lambda: nullcontext(Mock())))


def _context(options, state_values=None, scheduled=None, targeted=None):
    scheduled = set(
        scheduled
        or {
            "velocity",
            "velocity_analysis",
            "waveform_shape_metrics",
        }
    )
    return SimpleNamespace(
        state=_State(state_values),
        options_for=lambda pipeline: frozenset(options.get(pipeline, ())),
        pipeline_scheduled=lambda pipeline: pipeline in scheduled,
        pipeline_targeted=lambda pipeline: pipeline in (
            scheduled if targeted is None else set(targeted)
        ),
        option_enabled=lambda name, pipeline=None: name
        in options.get(pipeline or "velocity_analysis", ()),
    )


@pytest.mark.parametrize(("method", "empty_vein"), [
    ("frequency_bands", False), ("frequency_bands", True), ("doppler_moments", False),
])
def test_bandratio_vessel_frequency_graphs_use_a_log_y_axis(tmp_path, method, empty_vein):
    frequency = np.array([0.121, 0.0, np.nan, 0.125])
    background = np.array([0.122, 0.123, 0.124, 0.126])
    time = np.arange(frequency.size)
    velocity = SimpleNamespace(
        provenance={"velocity_estimation_method": method},
        artery=SimpleNamespace(frms=frequency, frms_background=background, delta_frms=frequency),
        vein=SimpleNamespace(
            frms=np.zeros_like(frequency) if empty_vein else frequency,
            frms_background=np.full_like(background, np.nan) if empty_vein else background,
            delta_frms=frequency,
        ),
        vessel_frms_background=background,
        continuous=lambda vessel: frequency,
    )
    ctx = PulseFigureContext(
        output=None, stem="scan", time=time, dt_seconds=1.0, moment0_average=None,
        artery_mask=None, vein_mask=None, section_mask=None, velocity=velocity, per_beat_result=None,
    )
    expected_scale = "log" if method == "frequency_bands" else "linear"

    def check_figure(fig, suffix):
        ax, = fig.axes
        if suffix in ("f_artery_graph.png", "f_vein_graph.png"):
            assert ax.get_yscale() == expected_scale
            assert ax.get_xscale() == "linear"
            assert "kHz" in ax.get_ylabel()
            if expected_scale == "log":
                fig.canvas.draw()
                values = ax.lines[0].get_ydata()
                if empty_vein and suffix == "f_vein_graph.png":
                    assert np.isnan(values).all()
                else:
                    np.testing.assert_allclose(values, [1.21e-4, np.nan, np.nan, 1.25e-4])
                    lower, upper = ax.get_ylim()
                    labels = ax.get_yticklabels(which="both")
                    assert sum(lower <= label.get_position()[1] <= upper and bool(label.get_text())
                               for label in labels) >= 2
        else:
            assert ax.get_yscale() == "linear"
        export._plt().close(fig)
        return tmp_path / suffix

    writer = Mock(save_figure=check_figure)
    assert len(signals._export_signal_plots(writer, ctx)) == 5


@pytest.mark.parametrize("source_name", ["moment0ff", "M0FF", None])
def test_pulse_velocity_overlays_use_the_flat_field_mean(tmp_path, monkeypatch, source_name):
    shape = (2, 4)
    expected_mean = np.arange(8, dtype=np.float32).reshape(shape) * 3
    volume = np.stack([expected_mean + offset for offset in range(-4, 5)])
    volume[4, 0, 1] = np.nan
    vessel_mask = np.zeros(shape, dtype=bool)
    vessel_mask[1, 1] = True
    vein_mask = np.zeros(shape, dtype=bool)
    reconstruction_mask = vessel_mask.copy()
    reconstruction_mask[0, 1] = True
    background_average = expected_mean[:, ::-1].copy()
    frequency_average = expected_mean[::-1].copy() * 1000
    velocity_values = np.ones(shape, dtype=np.float32)
    timing = SimpleNamespace(dt_seconds=0.1)
    source = SimpleNamespace(
        holodoppler=SimpleNamespace(timing=timing),
        segmentation=SimpleNamespace(vessels=SimpleNamespace(artery=vessel_mask, vein=vein_mask)),
    )
    velocity = SimpleNamespace(
        continuous=lambda *args, **kwargs: np.ones(volume.shape[0]),
        maps=SimpleNamespace(
            background_average=background_average,
            frms_average=frequency_average,
            frms_background_average=frequency_average,
            delta_frms_average=frequency_average,
            velocity=None,
            velocity_average_masked=velocity_values,
            section_mask=np.ones(shape, dtype=bool),
            background_reconstruction_mask=reconstruction_mask,
        ),
    )
    analysis = SimpleNamespace(source_data=SimpleNamespace(source=source), velocity=velocity, per_beat_result=None)
    images = {}

    def record_overlay(writer, fig, suffix, **kwargs):
        background, overlay = fig.axes[0].images
        images[suffix] = np.array(background.get_array())
        if suffix.startswith("artery"):
            np.testing.assert_array_equal(overlay.get_array()[..., 3] > 0, vessel_mask)
        export._plt().close(fig)
        return [tmp_path / suffix]

    monkeypatch.setattr(export, "EXPORTERS", (frequency_maps._export_frequency_maps, flow_maps._export_flow_maps))
    monkeypatch.setattr(export, "export_cross_section_profile_artifacts", lambda *_: [])
    monkeypatch.setattr(export.FigureArtifactWriter, "path", lambda self, suffix: tmp_path / suffix)
    def record_image(writer, image, suffix):
        images[suffix] = image
        return tmp_path / suffix

    def record_figure(writer, fig, suffix, **kwargs):
        images[suffix] = fig.axes[0].images[0].get_array()
        export._plt().close(fig)
        return tmp_path / suffix

    monkeypatch.setattr(export.FigureArtifactWriter, "save_image", record_image)
    monkeypatch.setattr(export.FigureArtifactWriter, "save_figure", record_figure)
    monkeypatch.setattr(export.FigureArtifactWriter, "save_figure_pair", record_overlay)
    monkeypatch.setattr(frequency_maps, "_heatmap_with_colorbar", lambda *a, **kw: [])
    monkeypatch.setattr(flow_maps, "_image_map", lambda *a, **kw: tmp_path / "flow.png")
    monkeypatch.setattr(flow_maps, "_colorbar", lambda *a, **kw: tmp_path / "colorbar.png")
    monkeypatch.setattr(flow_maps, "_histogram_plot", lambda *a: [])
    monkeypatch.setattr(flow_maps, "_combined_plot", lambda *a: tmp_path / "combined.png")

    with h5py.File(tmp_path / "hd.h5", "w") as hd:
        if source_name is not None:
            hd.create_dataset(source_name, data=volume)
        adapter = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        ctx = SimpleNamespace(
            inputs=SimpleNamespace(hd=SimpleNamespace(as_holodoppler=lambda: adapter)),
            output=SimpleNamespace(
                available=True, manager=OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo")),
            ),
            dag=SimpleNamespace(require={
                "analysis": analysis,
                "vessel_neighborhoods": VesselNeighborhoods(
                    artery_outer=np.zeros_like(vessel_mask), artery_inner=vessel_mask,
                    vein_outer=np.zeros_like(vein_mask), vein_inner=vein_mask,
                ),
            }.__getitem__),
            state=_State(),
        )
        analysis_builder._pulse_figures(ctx)

    flow_background = expected_mean if source_name else background_average
    separate_background = expected_mean if source_name else frequency_average / 1000
    outside = images["v_map.png"][~vessel_mask]
    np.testing.assert_allclose(outside, np.repeat((flow_background[~vessel_mask] / 21)[:, None], 3, axis=1))
    assert np.ptp(images["v_map.png"][vessel_mask]) > 0
    for vessel in ("artery", "vein"):
        np.testing.assert_allclose(images[f"{vessel}_seg_map_bkg.png"], separate_background)
    reconstructed = images["f_bkg_reconstructed_map.png"]
    np.testing.assert_array_equal(np.ma.getmaskarray(reconstructed), ~reconstruction_mask)
    np.testing.assert_allclose(reconstructed.compressed(), frequency_average[reconstruction_mask] / 1000)


@pytest.mark.parametrize("method", ["frequency_bands", "doppler_moments"])
def test_standalone_and_combined_histograms_use_the_same_workflow_samples(tmp_path, monkeypatch, method):
    artery = np.array([[True, True, True], [False, False, False]])
    vein = np.array([[False, False, False], [True, True, False]])
    section = np.array([[True, True, False], [True, True, True]])
    artery_inner = np.array([[True, False, False], [False, False, False]])
    frames = np.array([[[60, 0, 100], [0, 35, 0]], [[0, 2, 100], [0, 40, 0]]], dtype=np.float32)
    average = frames.mean(axis=0)
    velocity = SimpleNamespace(
        provenance={"velocity_estimation_method": method},
        maps=SimpleNamespace(velocity=frames, velocity_average_masked=average),
    )
    ctx = PulseFigureContext(
        output=None, stem="scan", time=np.array([0, 1]), dt_seconds=1.0, moment0_average=average,
        artery_mask=artery, vein_mask=vein, section_mask=section, velocity=velocity,
        per_beat_result=None, vessel_neighborhoods=VesselNeighborhoods(
            artery_outer=np.zeros_like(artery), artery_inner=artery_inner,
            vein_outer=np.zeros_like(vein), vein_inner=vein,
        ),
    )
    images = {}
    colorbars = {}
    histogram_colors = {}

    def capture(writer_figure, suffix, **_kwargs):
        artists = [im for ax in writer_figure.axes for im in ax.images]
        images[suffix] = [(np.array(im.get_array()), im.get_extent()) for im in artists]
        if suffix.endswith("_colorbar.png"):
            axis, = writer_figure.axes
            colors = next(item for item in axis.collections if item.get_array() is not None)
            colorbars[suffix] = (axis.get_xlim(), axis.get_xlabel(), colors.cmap(np.linspace(0, 1, 5)))
        elif suffix.startswith("histogramVelocity"):
            histogram, = artists
            levels = np.linspace(0, histogram.norm.vmax, 5)
            histogram_colors[suffix] = histogram.cmap(histogram.norm(levels))
        export._plt().close(writer_figure)
        return tmp_path / suffix

    writer = Mock()
    writer.save_figure.side_effect = capture
    writer.save_figure_pair.side_effect = lambda *a, **kw: [capture(*a, **kw)]
    monkeypatch.setattr(flow_maps, "_image_map", lambda *a, **kw: tmp_path / "map.png")
    monkeypatch.setattr(flow_maps, "_colorbar", lambda *a, **kw: tmp_path / "bar.png")
    flow_maps._export_flow_maps(writer, ctx)

    artery_image, = images["histogramVelocityartery.png"]
    vein_image, = images["histogramVelocityvein.png"]
    for vessel in ("artery", "vein"):
        axis_limits, label, colors = colorbars[f"histogramVelocity{vessel}_colorbar.png"]
        assert axis_limits == (0, 1)
        assert label == "Normalized probability"
        np.testing.assert_array_equal(colors, histogram_colors[f"histogramVelocity{vessel}.png"])
    _, combined_artery, combined_vein = images["AVGflowVideoCombined.png"]
    for (counts, extent), (combined_counts, combined_extent) in (
        (artery_image, combined_artery), (vein_image, combined_vein),
    ):
        np.testing.assert_array_equal(counts, combined_counts)
        assert extent == combined_extent
    if method == "frequency_bands":
        np.testing.assert_array_equal(artery_image[0].sum(axis=0), [1, 1])
        assert artery_image[1][2:] == [0, 2]
        assert not vein_image[0].any()
    else:
        np.testing.assert_array_equal(artery_image[0].sum(axis=0), [2, 2])
        np.testing.assert_array_equal(vein_image[0].sum(axis=0), [2, 2])
        assert artery_image[1][2:] == [0, 60]


@pytest.mark.parametrize("scheduled", [False, True])
@pytest.mark.parametrize(
    ("options", "expected"),
    [
        ((), False),
        (("segments", "quadrants"), False),
        (("segment_velocity_maps",), False),
        (("velocity_profiles",), True),
        (("velocity_profile_analysis",), True),
        (("velocity_profile_fft",), True),
    ],
)
def test_longitudinal_velocity_profiles_require_a_profile_consumer(
    options, expected, scheduled,
):
    source = SimpleNamespace(
        source=SimpleNamespace(
            segmentation=SimpleNamespace(
                vessels=SimpleNamespace(artery="artery_mask", vein="vein_mask"),
                optic_disc="optic_disc",
            ),
        ),
        profile_settings="settings",
        provenance={"beat_index_base": 0},
    )
    ctx = _context(
        {"velocity_analysis": options},
        scheduled={"velocity_analysis"} if scheduled else {"waveform_shape_metrics"},
    )
    ctx.output = _unpublished_output()
    with patch.object(
        analysis_builder,
        "analyze_velocity_segment_profiles",
        return_value={"artery": "artery", "vein": "vein"},
    ) as analyze:
        analysis_builder._segment_velocity_inputs(
            "velocity_map", source, "rings", ctx, cycle_boundary_indexes=(0, 5, 10),
        )
    assert analyze.call_args.kwargs["compute_longitudinal_profiles"] is (
        expected and scheduled
    )
    assert analyze.call_args.kwargs["compute_transverse_profiles"] is (
        expected and scheduled
    )


@pytest.mark.parametrize(
    ("blood_volume_rate_options", "expected"),
    [
        ((), False),
        (("masked_edges",), False),
        (("gradient_edges",), True),
        (("gradient_edges", "masked_edges"), True),
    ],
)
def test_only_gradient_edge_flow_requires_transverse_velocity_profiles(
    blood_volume_rate_options, expected,
):
    source = SimpleNamespace(
        source=SimpleNamespace(
            segmentation=SimpleNamespace(
                vessels=SimpleNamespace(artery="artery_mask", vein="vein_mask"),
                optic_disc="optic_disc",
            ),
        ),
        profile_settings="settings",
        provenance={"beat_index_base": 0},
    )
    ctx = _context(
        {
            "velocity_analysis": ("segments",),
            "blood_volume_rate": blood_volume_rate_options,
        },
        scheduled={"velocity_analysis", "blood_volume_rate"},
    )
    ctx.output = _unpublished_output()
    with patch.object(
        analysis_builder,
        "analyze_velocity_segment_profiles",
        return_value={"artery": "artery", "vein": "vein"},
    ) as analyze:
        analysis_builder._segment_velocity_inputs(
            "velocity_map", source, "rings", ctx, cycle_boundary_indexes=(0, 5, 10),
        )
    assert analyze.call_args.kwargs["compute_transverse_profiles"] is expected
    assert analyze.call_args.kwargs["compute_longitudinal_profiles"] is False


@pytest.mark.parametrize("video_available", [False, True])
def test_maps_stage_collects_ranges_only_when_video_is_available(video_available):
    analysis = SimpleNamespace(
        artery_segments=None, vein_segments=None, cycle_boundary_indexes=(0, 5, 10),
        velocity=None,
    )
    dag = Mock()
    dag.require.return_value = analysis
    ctx = SimpleNamespace(dag=dag, output=_unpublished_output())
    ctx.output.available = video_available
    with patch.object(
        analysis_builder, "prepare_segment_velocity_maps_per_beat", return_value=(None, None),
    ) as prepare:
        analysis_builder._maps(ctx)

    ranges = prepare.call_args.kwargs["video_ranges"]
    assert ranges == {} if video_available else ranges is None
    dag.handoff.assert_any_call("map_video_ranges", ranges)


class VelocityAnalysisPipelineTests(unittest.TestCase):
    def test_velocity_flow_gifs_are_opt_in_and_do_not_require_segments(self) -> None:
        load_pipeline_catalog()
        descriptor = PIPELINE_REGISTRY["velocity_analysis"]
        option = next(option for option in descriptor.options if option.name == "velocity_flow_gifs")
        self.assertFalse(option.default_enabled)
        self.assertFalse(option.requires)
        stages = analysis_builder.velocity_analysis_graph(
            options=(option.name,), pulse_figures=False,
        ).plan(external_products=(item.alias for item in descriptor.product_requires)).order
        self.assertIn("pulse_figures", stages)
        self.assertNotIn("segments", stages)

    def test_profile_options_are_disabled_by_default(self) -> None:
        load_pipeline_catalog()
        options = {
            option.name: option
            for option in PIPELINE_REGISTRY["velocity_analysis"].options
        }
        profiles = options["velocity_profiles"]
        self.assertEqual(("segments",), options["segment_velocity_maps"].requires)
        self.assertEqual(("segments",), options["velocity_profiles"].requires)
        self.assertEqual(("segments",), options["quadrants"].requires)
        analysis = options["velocity_profile_analysis"]
        fft = options["velocity_profile_fft"]
        self.assertFalse(profiles.default_enabled)
        self.assertFalse(analysis.default_enabled)
        self.assertFalse(fft.default_enabled)
        self.assertEqual(("velocity_profiles",), analysis.requires)
        self.assertEqual(("velocity_profiles",), fft.requires)
        descriptor = PIPELINE_REGISTRY["velocity_analysis"]
        for selected, present, absent in (
            ((), (), ("segments", "maps", "profiles", "profile_fits", "profile_fft", "quadrants")),
            (("segments",), ("segments",), ("maps", "profiles", "profile_fft")),
            (("velocity_profiles",), ("segments", "profiles"), ("maps", "profile_fits", "profile_fft")),
            (("velocity_profile_analysis",), ("segments", "profiles", "profile_fits"), ("maps", "profile_fft")),
            (("velocity_profile_fft",), ("segments", "profiles", "profile_fft"), ("maps", "profile_fits")),
            (("segment_velocity_maps",), ("segments", "maps", "map_videos"), ("profiles", "profile_fft")),
        ):
            stages = descriptor.build_graph(selected).plan(
                external_products=(item.alias for item in descriptor.product_requires),
            ).order
            self.assertTrue(set(present).issubset(stages))
            self.assertTrue(set(absent).isdisjoint(stages))


    def test_core_segment_requirement_uses_synchronized_segment_selection(self) -> None:
        ctx = _context(
            {
                "velocity_analysis": ("segments",),
                "waveform_shape_metrics": ("segments",),
            }
        )

        self.assertTrue(analysis_builder._segments_required(ctx))

        ctx = _context(
            {
                "velocity_analysis": ("segment_velocity_maps",),
                "waveform_shape_metrics": (),
            }
        )

        self.assertTrue(analysis_builder._segments_required(ctx))

        ctx = _context(
            {
                "velocity_analysis": (),
                "waveform_shape_metrics": ("segments",),
            }
        )

        self.assertTrue(analysis_builder._segments_required(ctx))

        ctx = _context(
            {
                "velocity_analysis": (),
                "waveform_shape_metrics": ("quadrants",),
            }
        )

        self.assertTrue(analysis_builder._segments_required(ctx))

        ctx = _context(
            {
                "velocity_analysis": (),
                "waveform_shape_metrics": (),
            }
        )

        self.assertFalse(analysis_builder._segments_required(ctx))

        ctx = _context(
            {
                "velocity_analysis": (),
                "waveform_shape_metrics": ("segments",),
            },
            scheduled={"velocity", "velocity_analysis"},
        )

        self.assertFalse(analysis_builder._segments_required(ctx))


    def test_core_skips_segment_extraction_when_not_required(self) -> None:
        analysis = SimpleNamespace(
            cycle_boundary_indexes=np.asarray([0, 1], dtype=np.int32),
            cardiac_cycle=SimpleNamespace(spectral="cardiac_cycle"),
            continuous=lambda vessel, raw=False: np.asarray(
                [1.0, 2.0], dtype=np.float32
            ),
        )
        source = SimpleNamespace(
            timing=SimpleNamespace(dt_seconds=0.1),
            provenance={"beat_index_base": 0},
        )
        ctx = SimpleNamespace()

        with patch.object(analysis_builder, "_segment_velocity_inputs") as extract:
            artery, vein = analysis_builder._build_segments(
                ctx,
                analysis,
                source,
                segments_required=False,
            )

        extract.assert_not_called()
        self.assertIsNone(artery)
        self.assertIsNone(vein)

    def test_core_plain_profiles_do_not_stream_fft_or_retain_velocity_maps(self) -> None:
        source = SimpleNamespace(
            source=SimpleNamespace(
                segmentation=SimpleNamespace(
                    vessels=SimpleNamespace(
                        artery="artery_mask",
                        vein="vein_mask",
                    ),
                    optic_disc="optic_disc",
                ),
            ),
            profile_settings="settings",
            provenance={"beat_index_base": 1},
        )
        ctx = SimpleNamespace(
            pipeline_scheduled=lambda name: name == "velocity_analysis",
            option_enabled=lambda name, pipeline=None: name == "velocity_profiles",
            inputs=SimpleNamespace(
                hd=SimpleNamespace(filename="hd.h5"),
                dv=SimpleNamespace(filename="dv.h5"),
            ),
            state=SimpleNamespace(raw={}),
            output=_unpublished_output(),
        )

        with patch.object(
            analysis_builder,
            "analyze_velocity_segment_profiles",
            return_value={"artery": "artery", "vein": "vein"},
        ) as analyze:
            artery, vein = analysis_builder._segment_velocity_inputs(
                "velocity_map",
                source,
                "rings",
                ctx,
                cycle_boundary_indexes=(1, 6, 11),
            )

        self.assertEqual(("artery", "vein"), (artery, vein))
        self.assertFalse(analyze.call_args.kwargs["retain_velocity_maps"])
        self.assertFalse(analyze.call_args.kwargs["velocity_profile_fft"])
        self.assertEqual(
            (1, 6, 11),
            analyze.call_args.kwargs["cycle_boundary_indexes"],
        )
        self.assertEqual(1, analyze.call_args.kwargs["index_base"])

    def test_core_explicit_fft_option_streams_fft_without_retaining_maps(self) -> None:
        source = SimpleNamespace(
            source=SimpleNamespace(
                segmentation=SimpleNamespace(
                    vessels=SimpleNamespace(
                        artery="artery_mask",
                        vein="vein_mask",
                    ),
                    optic_disc="optic_disc",
                ),
            ),
            profile_settings="settings",
            provenance={"beat_index_base": 0},
        )
        ctx = SimpleNamespace(
            pipeline_scheduled=lambda name: name == "velocity_analysis",
            option_enabled=lambda name, pipeline=None: name
            in {"velocity_profiles", "velocity_profile_fft"},
            inputs=SimpleNamespace(
                hd=SimpleNamespace(filename="hd.h5"),
                dv=SimpleNamespace(filename="dv.h5"),
            ),
            state=SimpleNamespace(raw={}),
            output=_unpublished_output(),
        )
        with patch.object(
            analysis_builder,
            "analyze_velocity_segment_profiles",
            return_value={"artery": "artery", "vein": "vein"},
        ) as analyze:
            analysis_builder._segment_velocity_inputs(
                "velocity_map",
                source,
                "rings",
                ctx,
                cycle_boundary_indexes=(0, 5, 10),
            )
        self.assertTrue(analyze.call_args.kwargs["velocity_profile_fft"])
        self.assertFalse(analyze.call_args.kwargs["retain_velocity_maps"])


    def test_pdf_report_requires_pulse_pngs(self) -> None:
        ctx = _context(
            {"velocity_analysis": (), "waveform_shape_metrics": ()},
            scheduled={
                "velocity",
                "velocity_analysis",
                "waveform_shape_metrics",
                "pdf_report",
            },
        )

        self.assertTrue(analysis_builder._pulse_pngs_required(ctx))

    def test_downstream_dependency_does_not_require_pulse_pngs(self) -> None:
        ctx = _context(
            {"velocity_analysis": ()},
            scheduled={"velocity", "velocity_analysis", "blood_volume_rate"},
            targeted={"blood_volume_rate"},
        )

        self.assertFalse(analysis_builder._pulse_pngs_required(ctx))


if __name__ == "__main__":
    unittest.main()

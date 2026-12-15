"""Numerical contracts for blood-volume-rate calculations."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from app_settings import UserSettings
from calculations.blood_volume_rate import (
    circular_lumen_flow,
    mask_derived_lumen_geometry,
    total_masked_edges_flow,
)
from calculations.math import nanmean_float32
from calculations.topology import AnnulusGeometry
from input_output.schema import EyeFlowOutputPaths
from pipeline_engine import DatasetValue
from pipelines.blood_volume_rate.outputs import (
    BLOOD_VOLUME_RATE_ENVELOPE_GRAY,
    LUMEN_DIAMETER_FIGURE_ASPECT_RATIO,
    _blood_volume_rate_figure,
    _lumen_diameter_distribution_figure,
    pack_gradient_edge_outputs,
    pack_mask_derived_outputs,
)
from pipelines.profile_outputs import profile_dataset


def _expected_circular_lumen_flow(velocity, diameter_mm) -> np.ndarray:
    diameter = np.asarray(diameter_mm, dtype=np.float32)
    area = np.float32(np.pi / 4.0) * diameter**2
    return np.asarray(velocity, dtype=np.float32) * area


def test_mask_geometry_and_signed_flow_without_size_correction() -> None:
    labels = np.asarray(
        [
            [0, 1, 1, 0],
            [0, 1, 1, 0],
            [0, 1, 1, 0],
            [0, 1, 1, 0],
        ],
        dtype=np.int32,
    )
    topology = SimpleNamespace(
        labels=labels,
        branch_ids=np.asarray([1], dtype=np.int32),
        annulus_masks=np.ones((1, 4, 4), dtype=bool),
        ring_settings=AnnulusGeometry(0.0, 0.5, 0.5, 1, 0.5),
    )
    diameters, areas, widths = mask_derived_lumen_geometry(
        (topology,),
        pixel_size_mm=0.1,
    )
    expected_diameter = 8 * 0.1 / widths[0]
    np.testing.assert_array_equal(areas[0], [[8]])
    np.testing.assert_allclose(diameters[0], [[expected_diameter]])

    velocity = np.full((8, 1, 1, 1), -2.0, dtype=np.float32)
    rate = circular_lumen_flow(velocity, diameters[0])
    expected_rate = _expected_circular_lumen_flow(-2.0, expected_diameter)
    np.testing.assert_allclose(rate, expected_rate)
    np.testing.assert_allclose(total_masked_edges_flow(rate), expected_rate)


@pytest.mark.parametrize("correction", [False, True])
def test_flow_scales_with_selected_vessel_size_correction(correction) -> None:
    velocity = np.asarray([2.0, -2.0, np.nan], dtype=np.float32).reshape(3, 1, 1, 1)
    diameters = np.asarray([[0.04, 0.08, 0.16]], dtype=np.float32)
    rate = circular_lumen_flow(
        np.broadcast_to(velocity, (3, 1, 1, 3)), diameters,
        vessel_size_correction=correction,
    )
    expected = np.pi * np.array([0.0008, 0.0032, 0.0128])
    if correction:
        expected /= np.sqrt([0.5, 1.0, 2.0])
    np.testing.assert_allclose(rate[0, 0, 0], expected)
    np.testing.assert_allclose(rate[1], -rate[0])
    assert np.isnan(rate[2]).all()


def test_total_masked_edges_flow_uses_centered_periodic_nine_point_window() -> None:
    rate = np.zeros((10, 1, 1, 1), dtype=np.float32)
    rate[0] = 9.0

    expected = np.ones((10, 1), dtype=np.float32)
    expected[5, 0] = 0.0
    np.testing.assert_array_equal(total_masked_edges_flow(rate), expected)


@pytest.mark.parametrize("correction", [False, True])
def test_output_packers_keep_paths_units_and_valid_provenance(correction) -> None:
    topology = SimpleNamespace(
        valid_segments=np.ones((5, 2), dtype=bool),
    )
    profiles = np.broadcast_to(
        np.asarray([0.0, 1.0, 4.0, 9.0, 16.0, 25.0], dtype=np.float32),
        (5, 2, 3, 6),
    ).copy()
    velocity_segments = SimpleNamespace(
        profile=SimpleNamespace(
            topology=topology,
            transverse=SimpleNamespace(masked=profiles),
            sample_spacing_mm=0.02,
        ),
    )
    gradient_segments = SimpleNamespace(
        topology=topology,
    )
    cycle_boundaries = np.asarray([0, 2], dtype=np.int32)
    profile_dataset_value = profile_dataset(
        profiles,
        cycle_boundaries,
        index_base=0,
        valid_segments=np.ones((5, 2), dtype=bool),
    )
    edge_shape = profile_dataset_value.data.shape[1:]
    edges = {}
    schema = EyeFlowOutputPaths.active()
    for vessel in ("Artery", "Vein"):
        root = (
            f"{schema.spatial_gradient_metrics_root}/{vessel}/"
            "Transverse/Masked/tbkr"
        )
        edges[f"{root}/left_edge_index"] = DatasetValue(
            np.full(edge_shape, 0.5, dtype=np.float32)
        )
        edges[f"{root}/right_edge_index"] = DatasetValue(
            np.full(edge_shape, 3.5, dtype=np.float32)
        )
    gradient_products = SimpleNamespace(
        artery_segments=gradient_segments,
        vein_segments=gradient_segments,
        outputs=edges,
    )

    topology = SimpleNamespace(
        labels=np.ones((4, 4), dtype=np.int32),
        branch_ids=np.asarray([1], dtype=np.int32),
        annulus_masks=np.ones((1, 4, 4), dtype=bool),
        ring_settings=AnnulusGeometry(0.0, 0.5, 0.5, 1, 0.5),
    )
    safe_velocity = np.full((8, 1, 1, 1), -2.0, dtype=np.float32)
    with UserSettings(values={"bvr_vessel_size_correction": correction}).activate():
        gradient_outputs = pack_gradient_edge_outputs(
            velocity_segments, velocity_segments, gradient_products, cycle_boundaries,
            index_base=0,
        )
        transient_gradient_outputs = pack_gradient_edge_outputs(
            velocity_segments, velocity_segments, gradient_products, cycle_boundaries,
            index_base=0, gradient_sources_persisted=False,
        )
        mask_outputs = pack_mask_derived_outputs(
            {"artery": topology, "vein": topology},
            {
                schema.artery_per_beat.segment_velocity_signal: safe_velocity,
                schema.vein_per_beat.segment_velocity_signal: safe_velocity,
            },
            pixel_size_mm=0.1,
        )
    outputs = {**gradient_outputs, **mask_outputs}

    expected_gradient_rate = circular_lumen_flow(
        nanmean_float32(profile_dataset_value.data, axis=0),
        np.full(edge_shape, (3.5 - 0.5) * 0.02, dtype=np.float32),
        vessel_size_correction=correction,
    )

    for vessel_paths in (
        schema.blood_volume_rate.artery,
        schema.blood_volume_rate.vein,
    ):
        for path in (
            vessel_paths.dynamic_edges,
            vessel_paths.static_edges,
            vessel_paths.masked_edges,
            vessel_paths.total_masked_edges,
        ):
            assert path in outputs
            assert outputs[path].attrs["unit"] == "mm^3/s"
        for path in (vessel_paths.dynamic_edges, vessel_paths.static_edges, vessel_paths.masked_edges):
            assert outputs[path].attrs["vessel_size_correction"] == (
                "sqrt_diameter_over_0.08_mm" if correction else "disabled"
            )
        assert not gradient_outputs[vessel_paths.dynamic_edges].attrs[
            "source_velocity"
        ].startswith("/")
        persisted_attrs = gradient_outputs[vessel_paths.dynamic_edges].attrs
        assert persisted_attrs["source_edge_storage"] == "persisted_hdf5"
        assert persisted_attrs["source_left_edge_index"].startswith("/")
        transient_attrs = transient_gradient_outputs[
            vessel_paths.dynamic_edges
        ].attrs
        assert transient_attrs["source_edge_storage"] == "transient_run_state"
        assert "source_left_edge_index" not in transient_attrs
        assert "source_right_edge_index" not in transient_attrs
        assert transient_attrs["source_left_edge_calculation_key"].startswith(
            schema.spatial_gradient_metrics_root + "/"
        )
        np.testing.assert_allclose(
            gradient_outputs[vessel_paths.dynamic_edges].data,
            expected_gradient_rate,
        )
        np.testing.assert_allclose(
            gradient_outputs[vessel_paths.static_edges].data, expected_gradient_rate,
        )
        diameters, _, _ = mask_derived_lumen_geometry((topology,), pixel_size_mm=0.1)
        expected_masked_rate = circular_lumen_flow(
            safe_velocity, diameters[0], vessel_size_correction=correction,
        )
        np.testing.assert_allclose(mask_outputs[vessel_paths.masked_edges].data, expected_masked_rate)
        np.testing.assert_allclose(
            mask_outputs[vessel_paths.total_masked_edges].data,
            total_masked_edges_flow(expected_masked_rate),
        )
        assert (
            gradient_outputs[vessel_paths.dynamic_edges].attrs[
                "cross_section_model"
            ]
            == "circular_pi_diameter_squared_over_4"
        )
        assert (
            mask_outputs[vessel_paths.total_masked_edges].attrs["source"]
            == f"/{vessel_paths.masked_edges}"
        )


def test_blood_volume_rate_figure_plots_median_and_one_sd_over_beats() -> None:
    values = np.asarray(
        [
            [1.0, 2.0, 3.0],
            [4.0, 4.0, 4.0],
            [1.0, np.nan, 5.0],
        ]
    )

    fig = _blood_volume_rate_figure(values)
    ax = fig.axes[0]

    assert ax.get_title() == ""
    assert ax.get_xlabel() == r"Cardiac Phase $t/T$"
    assert ax.get_ylabel() == r"$Q(t)$ ($\mathrm{mm^3.s^{-1}}$)"
    assert ax.get_xlim() == (0.0, 1.0)
    assert len(ax.lines) == 3
    zero_line, median_line, mean_line = ax.lines
    np.testing.assert_allclose(mean_line.get_ydata(), [3.0, 3.0])
    assert mean_line.get_linestyle() == "--"
    assert mean_line.get_color() == "0.35"
    assert mean_line.get_linewidth() == 0.4
    assert ax.get_legend() is None
    assert ax.get_legend_handles_labels() == ([], [])
    np.testing.assert_allclose(zero_line.get_ydata(), [0.0, 0.0])
    assert zero_line.get_color() == "black"
    assert zero_line.get_linestyle() == ":"
    np.testing.assert_allclose(median_line.get_xdata(), [0.0, 0.5, 1.0])
    np.testing.assert_allclose(median_line.get_ydata(), [2.0, 4.0, 3.0])
    assert median_line.get_color() == "black"
    assert median_line.get_linestyle() == "-"

    assert len(ax.collections) == 1
    envelope = ax.collections[0]
    np.testing.assert_allclose(
        envelope.get_facecolor()[0, :3],
        np.full(3, float(BLOOD_VOLUME_RATE_ENVELOPE_GRAY)),
    )
    vertices = envelope.get_paths()[0].vertices
    expected_sd = [np.std([1.0, 2.0, 3.0]), 0.0, np.std([1.0, 5.0])]
    for time, center, sd in zip([0.0, 0.5, 1.0], [2.0, 4.0, 3.0], expected_sd):
        y_values = vertices[np.isclose(vertices[:, 0], time), 1]
        assert np.isclose(np.min(y_values), center - sd)
        assert np.isclose(np.max(y_values), center + sd)


def test_lumen_diameter_figure_keeps_statistics_out_of_the_plot() -> None:
    fig = _lumen_diameter_distribution_figure(
        np.asarray([60.0, 70.0, 80.0, 90.0])
    )
    ax = fig.axes[0]

    assert ax.get_legend() is None
    assert not ax.texts

    assert all(spine.get_visible() for spine in ax.spines.values())
    assert all(np.isclose(spine.get_linewidth(), 0.4) for spine in ax.spines.values())
    width, height = fig.get_size_inches()
    assert np.isclose(width / height, LUMEN_DIAMETER_FIGURE_ASPECT_RATIO)


def test_page_two_lumen_and_bvr_figures_have_identical_visible_plot_bounds() -> None:
    lumen = _lumen_diameter_distribution_figure(
        np.asarray([60.0, 70.0, 80.0, 90.0])
    )
    rate = _blood_volume_rate_figure(
        np.asarray([
            [-1234.0, 2345.0],
            [-3456.0, 4567.0],
            [5678.0, -6789.0],
            [7890.0, -8901.0],
        ])
    )

    np.testing.assert_allclose(
        lumen.axes[0].get_position().bounds,
        rate.axes[0].get_position().bounds,
    )
    np.testing.assert_allclose(lumen.get_size_inches(), rate.get_size_inches())
    for fig in (lumen, rate):
        fig.canvas.draw()
        tight = fig.axes[0].get_tightbbox(fig.canvas.get_renderer())
        assert tight.x0 >= fig.bbox.x0
        assert tight.y0 >= fig.bbox.y0
        assert tight.x1 <= fig.bbox.x1
        assert tight.y1 <= fig.bbox.y1

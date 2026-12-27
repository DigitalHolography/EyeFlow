"""Reference FFT averaging and HD spectral calibration contracts."""

import json
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from calculations.math.frequency import frequency_coordinates_khz
from input_output.readers.h5 import RawH5SourceReader
from input_output.writers.h5_output import PipelineH5Output
from input_output.schema import EyeFlowOutputPaths, HolodopplerSource
from pipelines.low_freq_spectra.frequency import write_frequency_bin_table
from pipelines.low_freq_spectra.gap_analysis import run_gap_analysis


def _write_frequency_table(h5, bin_count, sampling_frequency_hz):
    """Supply calibrated coordinates to tests of consumers, including synthetic domains."""
    output = SimpleNamespace(h5=PipelineH5Output(h5))
    hd = HolodopplerSource(
        RawH5SourceReader(h5file=h5, label="HD"), {"batch_size": 4 * bin_count},
    )
    schema = EyeFlowOutputPaths.active()
    if schema.sampling_frequency_hz not in h5:
        h5.create_dataset(schema.sampling_frequency_hz, data=sampling_frequency_hz)
    write_frequency_bin_table(output, bin_count, hd=hd)


def test_unbinned_coordinates_follow_standard_even_and_odd_fft_order():
    bin_count, sampling_frequency = 6, 12
    expected_hz = [0, 2, 4, -6, -4, -2]
    np.testing.assert_allclose(
        frequency_coordinates_khz(bin_count, sampling_frequency),
        np.asarray(expected_hz) / 1000,
    )


def test_frequency_table_matches_current_hd_selection_before_averaging(tmp_path):
    start, end = 0, 0.5
    schema = EyeFlowOutputPaths.active()
    fft_size, factor, fs = 256, 4, 37037
    raw = np.fft.fftfreq(fft_size, d=1 / fs)
    selected = np.r_[raw[:int(fft_size * end)], raw[int(fft_size * start) + fft_size // 2:]]
    expected = selected.reshape(-1, factor).mean(axis=1) / 1000
    with h5py.File(tmp_path / "hd.h5", "w") as hd, h5py.File(tmp_path / "out.h5", "w") as out:
        hd.create_dataset("HD_parameters", data=json.dumps({
            "batch_size": fft_size, "spectrogram_frequency_binning": factor,
            "spectrogram_frequency_start": start, "spectrogram_frequency_end": end,
        }))
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        out.create_dataset(schema.sampling_frequency_hz, data=fs)
        write_frequency_bin_table(SimpleNamespace(h5=PipelineH5Output(out)), expected.size, hd=source)
        table = out[schema.spectrograms_frequency_bin_table]
        np.testing.assert_allclose(table[:], expected, rtol=1e-7)
        assert table.attrs["frequency_selection_source"] == "/HD_parameters"
        assert table.attrs["spectrogram_frequency_start"] == start
        assert table.attrs["spectrogram_frequency_end"] == end
        assert table.attrs["frequency_bin_spacing_khz"] == pytest.approx(0.578703125)
        assert table.attrs["bin_domain_split_index"] == np.count_nonzero(expected >= 0)
        if start == 0 and end == 0.5:
            assert table.shape == (64,)
            assert table[0] == pytest.approx(0.217013671875)
            assert table[5] == pytest.approx(3.110529296875)


@pytest.mark.parametrize("embedded", [True, False])
def test_welch_segment_length_sets_fft_grid_without_changing_cadence(tmp_path, embedded):
    schema = EyeFlowOutputPaths.active()
    metadata = {
        "batch_size": 512, "batch_stride": 640, "sampling_freq": 64000, "skip_every": 2,
        "welch_enabled": True, "welch_batch_size": 256, "welch_stride": 128,
        "spectrogram_frequency_binning": 2,
        "spectrogram_frequency_start": 0.125, "spectrogram_frequency_end": 0.375,
    }
    # HD selects two 96-bin runs from each 256-point periodogram, then averages pairs.
    raw = np.fft.fftfreq(256, d=1 / 32000)
    expected = np.r_[raw[:96], raw[160:]].reshape(-1, 2).mean(axis=1) / 1000
    with h5py.File(tmp_path / "hd.h5", "w") as hd, h5py.File(tmp_path / "out.h5", "w") as out:
        hd["HD_parameters"] = json.dumps(metadata if embedded else {"sampling_freq": 64000})
        source = HolodopplerSource(
            RawH5SourceReader(h5file=hd, label="HD"),
            {"welch_enabled": False, "batch_size": 512} if embedded else metadata,
        )
        out[schema.sampling_frequency_hz] = source.sampling_frequency_hz()
        write_frequency_bin_table(SimpleNamespace(h5=PipelineH5Output(out)), expected.size, hd=source)
        table = out[schema.spectrograms_frequency_bin_table]
        np.testing.assert_allclose(table[:], expected)
        assert table.attrs["fft_bin_count_parameter"] == "welch_batch_size"
        expected_source = "/HD_parameters" if embedded else "parameters.json"
        assert table.attrs["fft_bin_count_source_path"] == expected_source
        assert table.attrs["frequency_selection_source"] == expected_source
        assert table.attrs["fft_bin_count"] == 256
        assert table.attrs["frequency_bin_spacing_khz"] == pytest.approx(0.25)
        assert source.timing().dt_seconds == pytest.approx(0.01)


@pytest.mark.parametrize("size", [None, True, 0, 4.5, 1024])
def test_invalid_active_welch_size_cannot_fall_back_to_outer_batch(tmp_path, size):
    with h5py.File(tmp_path / "hd.h5", "w") as hd:
        hd["HD_parameters"] = json.dumps({
            "batch_size": 512, "welch_enabled": True, "welch_batch_size": size,
        })
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        with pytest.raises(ValueError, match="welch_batch_size"):
            source.spectrogram_frequency_parameters(128)


def test_unknown_or_inconsistent_export_geometry_skips_table_without_losing_power(tmp_path):
    batch_size, bin_count = 256, 63
    schema = EyeFlowOutputPaths.active()
    with h5py.File(tmp_path / "hd.h5", "w") as hd, h5py.File(tmp_path / "out.h5", "w") as out:
        hd.create_dataset("HD_parameters", data=json.dumps({"batch_size": batch_size}))
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        out.create_dataset(schema.sampling_frequency_hz, data=37037)
        out.create_dataset(schema.spectrograms_spatial_average, data=np.ones((2, bin_count)))
        write_frequency_bin_table(SimpleNamespace(h5=PipelineH5Output(out)), bin_count, hd=source)
        assert schema.spectrograms_frequency_bin_table not in out
        assert schema.spectrograms_spatial_average in out


@pytest.mark.parametrize("sampling", [
    {"skip_every": 2},
    {"spectral_sampling_freq_hz": 32000},
    {"skip_every": 2, "spectral_sampling_freq_hz": 32000},
])
def test_decimated_subselection_calibrates_bins_and_areas_without_retiming_frames(tmp_path, sampling):
    schema = EyeFlowOutputPaths.active()
    with h5py.File(tmp_path / "hd.h5", "w") as hd, h5py.File(tmp_path / "out.h5", "w") as out:
        hd["HD_parameters"] = json.dumps({
            "sampling_freq": 64000, "batch_stride": 640, "batch_size": 128,
            "spectrogram_frequency_start": 0.125, "spectrogram_frequency_end": 0.375,
            "spectrogram_frequency_binning": 3, **sampling,
        })
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        out[schema.sampling_frequency_hz] = source.sampling_frequency_hz()
        output = SimpleNamespace(h5=PipelineH5Output(out))
        write_frequency_bin_table(output, 32, hd=source)
        assert source.timing().dt_seconds == pytest.approx(0.01)
        assert out[schema.sampling_frequency_hz][()] == 64000
        assert out[schema.spectral_sampling_frequency_hz][()] == 32000
        table = out[schema.spectrograms_frequency_bin_table]
        # 48 nonnegative bins followed by the last 48 negative bins, averaged by threes.
        expected = np.r_[np.arange(48), np.arange(-48, 0)].reshape(32, 3).mean(axis=1) * 0.25
        np.testing.assert_allclose(table[:], expected)
        assert table.attrs["frequency_bin_spacing_khz"] == pytest.approx(0.75)
        spectrum = np.ones(32)
        spectrum[2], spectrum[28] = 10, 6
        out[schema.spectrograms_masked] = np.broadcast_to(spectrum, (9, 32))
        timing = SimpleNamespace(
            cycle_boundary_indexes=np.array([0, 4, 8]), cycle_durations_seconds=np.array([0.04, 0.04]),
            cardiac_cycle_source="artery", continuous=lambda vessel, raw: np.zeros(9),
        )
        metrics = run_gap_analysis(SimpleNamespace(output=output), timing)
        for name in ("A", "A_t"):
            data, attrs = metrics[f"{schema.spectrograms_masked_metrics_root}/{name}"]
            np.testing.assert_allclose(data, (10 / 2 + 25 + 6 / 2) * 0.75)
            assert attrs["sampling_frequency_hz"] == 32000
            assert attrs["sampling_frequency_source_path"] == "/" + schema.spectral_sampling_frequency_hz


@pytest.mark.parametrize("sampling", [
    {"skip_every": 0}, {"skip_every": 1.5}, {"skip_every": True},
    {"spectral_sampling_freq_hz": -5}, {"spectral_sampling_freq_hz": "bad"},
    {"skip_every": 2, "spectral_sampling_freq_hz": 64000},
])
def test_invalid_decimation_skips_calibrated_outputs(tmp_path, sampling):
    schema = EyeFlowOutputPaths.active()
    with h5py.File(tmp_path / "out.h5", "w") as out:
        out["HD_parameters"] = json.dumps({"batch_size": 16, **sampling})
        out[schema.sampling_frequency_hz] = 64000
        source = HolodopplerSource(RawH5SourceReader(h5file=out, label="HD"))
        write_frequency_bin_table(SimpleNamespace(h5=PipelineH5Output(out)), 16, hd=source)
        assert schema.spectrograms_frequency_bin_table not in out
        assert schema.spectral_sampling_frequency_hz not in out
        assert out[schema.sampling_frequency_hz][()] == 64000

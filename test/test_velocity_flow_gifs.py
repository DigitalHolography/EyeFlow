"""Exercise the velocity GIF option through a multi-workflow acquisition."""

import json

import h5py
import numpy as np
from PIL import Image, ImageSequence

from app_settings import UserSettings
from calculations.topology import annulus_mask
from input_output.output_manager import OutputManager
from input_output.runs.layout import HoloRunLayout
from input_output.schema.doppler_view import DV_ARTERY_MASK_PATH, DV_VEIN_MASK_PATH
from input_output.schema.holodoppler import HD_BAND_HF_PATH, HD_BAND_LF_PATH
from pipeline_engine.execution.runtime import run_pipelines_to_output
from pipelines import load_pipeline_catalog
from pipelines.velocity_analysis import runner
from pipelines.velocity_analysis.artifacts.figures import flow_gifs


def test_velocity_flow_gifs_use_matching_frames_and_timing(tmp_path, inline_output_service, monkeypatch):
    hd_path = tmp_path / "HD.h5"
    dv_path = tmp_path / "DV.h5"
    low = np.ones((12, 40, 40), dtype=np.float32)
    high = 2 * low
    high[:6, 20, 29], high[6:, 20, 29] = 5, 7
    high[:6, 20, 11], high[6:, 20, 11] = 1, 3
    artery = np.zeros(low.shape[1:], dtype=bool)
    artery[18:23, 26:33] = True
    vein = np.zeros_like(artery)
    vein[18:23, 7:14] = True
    disc = np.zeros_like(artery)
    disc[18:23, 18:23] = True
    with h5py.File(hd_path, "w") as hd:
        hd["HD_parameters"] = json.dumps({
            "sampling_freq": 100, "batch_stride": 2, "pixel_pitch": [20e-6, 20e-6],
        })
        hd["moment0"] = hd[HD_BAND_LF_PATH] = low
        hd["moment2"] = high**2
        hd[HD_BAND_HF_PATH] = high
    with h5py.File(dv_path, "w") as dv:
        dv[DV_ARTERY_MASK_PATH] = artery
        dv[DV_VEIN_MASK_PATH] = vein
        dv["segmentation/OpticDisc/mask"] = disc

    monkeypatch.setattr(runner, "_export_pulse_pngs", lambda *args: None)
    histogram_masks = []
    histogram_matrix = flow_gifs.histogram_matrix

    def record_histogram(frames, mask):
        histogram_masks.append(mask.copy())
        return histogram_matrix(frames, mask)

    monkeypatch.setattr(flow_gifs, "histogram_matrix", record_histogram)
    names = {"velocity", "topology_core", "velocity_analysis"}
    catalog, _ = load_pipeline_catalog()
    manager = OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo"))
    run_pipelines_to_output(
        output_manager=manager,
        pipelines=[pipeline for pipeline in catalog if pipeline.name in names],
        pipeline_options={"velocity_analysis": ("velocity_flow_gifs",)},
        holodoppler_h5=hd_path,
        dopplerview_h5=dv_path,
        settings=UserSettings(values={"velocity_estimation_method": "both"}),
    )

    section = annulus_mask(artery.shape, (20, 20), 0.10, 0.35)
    artery_core, vein_core = np.zeros_like(artery), np.zeros_like(vein)
    artery_core[20, 28:31] = True
    vein_core[20, 9:12] = True
    assert sorted(mask.tobytes() for mask in histogram_masks) == sorted(mask.tobytes() for mask in (
        artery & section, vein & section, artery_core & section, vein_core & section,
    ))

    for workflow in ("moments", "bandratio"):
        directory = manager.layout.ef_dir / "gif" / workflow
        assert {path.name for path in directory.iterdir()} == {
            f"scan_{name}_{workflow}.gif" for name in (
                "v_map", "histogramVelocityartery", "histogramVelocityvein", "AVGflowVideoCombined",
            )
        }
        for path in directory.iterdir():
            with Image.open(path) as gif:
                assert gif.n_frames == 4
                assert gif.info["loop"] == 0
                assert [frame.info["duration"] for frame in ImageSequence.Iterator(gif)] == [60] * 4
                last = np.asarray(gif.convert("RGB"))
                gif.seek(0)
                first = np.asarray(gif.convert("RGB"))
                if "histogram" in path.name:
                    # Check the distribution itself below the animated time label.
                    first, last = first[45:185], last[45:185]
                assert np.any(first != last), path.name

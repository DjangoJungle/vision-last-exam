#!/usr/bin/env python3
"""Unit tests for trans-contrail-adsb-attribution-001 offline verifier (v8)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

TASK_DIR = Path(__file__).resolve().parents[2]
GT = json.loads((TASK_DIR / "tests/gt.json").read_text(encoding="utf-8"))

spec = importlib.util.spec_from_file_location("vle_eval", TASK_DIR / "tests/evaluate.py")
assert spec and spec.loader
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def perfect_pred() -> dict:
    return {
        "camera_projection_model": GT["camera_projection_model"],
        "camera_focal_length_px": GT["camera_focal_length_px"],
        "camera_azimuth_offset_deg": GT["camera_azimuth_offset_deg"],
        "camera_principal_point_xy": list(GT["camera_principal_point_xy"]),
        "clock_offset_sec": GT["clock_offset_sec"],
        "anchored_contrail_forming_flights": list(GT["anchored_contrail_forming_flights"]),
        "anchored_non_forming_high_altitude_flights": list(GT["anchored_non_forming_high_altitude_flights"]),
        "anchored_contrail_peak_frames": dict(GT["anchored_contrail_peak_frames"]),
        "anchored_contrail_forming_mean_altitude_ft": GT["anchored_contrail_forming_mean_altitude_ft"],
        "unanchored_entry_time_sec": dict(GT["unanchored_entry_time_sec"]),
        "unanchored_inferred_altitude_ft": dict(GT["unanchored_inferred_altitude_ft"]),
        "jet_stream_wind_speed_mps": GT["jet_stream_wind_speed_mps"],
        "jet_stream_wind_from_radar_azimuth_deg": GT["jet_stream_wind_from_radar_azimuth_deg"],
    }


def main() -> None:
    ok, info = mod.evaluate(perfect_pred(), GT)
    assert ok, f"Exact GT should pass: {info}"

    pos_tid = next(k for k, v in GT["unanchored_entry_time_sec"].items() if v is not None)
    dry_tid = next(k for k, v in GT["unanchored_entry_time_sec"].items() if v is None)

    # Within-tolerance prediction should pass
    p = perfect_pred()
    p["camera_focal_length_px"] += 3.0
    p["camera_azimuth_offset_deg"] = (GT["camera_azimuth_offset_deg"] - 1.2) % 360.0
    p["camera_principal_point_xy"] = [GT["camera_principal_point_xy"][0] + 3.0, GT["camera_principal_point_xy"][1] - 3.0]
    p["clock_offset_sec"] += 10.0
    p["unanchored_entry_time_sec"][pos_tid] -= 15.0
    p["unanchored_inferred_altitude_ft"][pos_tid] += 2000.0
    ok, info = mod.evaluate(p, GT)
    assert ok, f"Within-tolerance prediction should pass: {info}"

    # Wrong projection model must fail
    p = perfect_pred()
    p["camera_projection_model"] = "equisolid"
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Wrong projection model must fail"

    # Off-center principal point error (> 5 px) must fail
    p = perfect_pred()
    p["camera_principal_point_xy"] = [450.0, 450.0]
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Uncalibrated image-center principal point must fail"

    # Single missed anchored contrail flight must fail
    p = perfect_pred()
    dropped = p["anchored_contrail_forming_flights"].pop()
    del p["anchored_contrail_peak_frames"][dropped]
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Missing even 1 anchored contrail flight must fail"

    # Single false-positive Mode-A dry decoy must fail
    p = perfect_pred()
    p["unanchored_entry_time_sec"][dry_tid] = 1000.0
    p["unanchored_inferred_altitude_ft"][dry_tid] = 36000.0
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "False positive on dry Mode-A decoy must fail"

    # Single Mode-A altitude error (> 2500 ft) must fail
    p = perfect_pred()
    p["unanchored_inferred_altitude_ft"][pos_tid] += 3000.0
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Large Mode-A altitude error must fail"

    # Missing key must fail
    p = perfect_pred()
    del p["jet_stream_wind_speed_mps"]
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Missing key must fail"

    print("All 8 unit tests PASSED for v8 trans-contrail-adsb-attribution-001!")


if __name__ == "__main__":
    main()

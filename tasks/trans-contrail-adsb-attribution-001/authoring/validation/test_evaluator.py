#!/usr/bin/env python3
"""Unit tests for trans-contrail-adsb-attribution-001 offline verifier."""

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
        "clock_offset_sec": GT["clock_offset_sec"],
        "anchored_contrail_forming_flights": list(GT["anchored_contrail_forming_flights"]),
        "anchored_non_forming_high_altitude_flights": list(GT["anchored_non_forming_high_altitude_flights"]),
        "anchored_contrail_peak_frames": dict(GT["anchored_contrail_peak_frames"]),
        "anchored_contrail_forming_mean_altitude_ft": GT["anchored_contrail_forming_mean_altitude_ft"],
        "unanchored_entry_time_sec": dict(GT["unanchored_entry_time_sec"]),
        "strongest_unanchored_track": GT["strongest_unanchored_track"],
    }


def main() -> None:
    ok, info = mod.evaluate(perfect_pred(), GT)
    assert ok, f"Exact GT should pass: {info}"

    # Within-tolerance 4D calibration + unanchored times should pass
    p = perfect_pred()
    p["camera_focal_length_px"] += 3.0
    p["camera_azimuth_offset_deg"] = (GT["camera_azimuth_offset_deg"] - 1.2) % 360.0
    p["clock_offset_sec"] += 10.0
    p["unanchored_entry_time_sec"]["ANON-01"] -= 25.0
    ok, info = mod.evaluate(p, GT)
    assert ok, f"Within-tolerance prediction should pass: {info}"

    # Wrong projection model must fail
    p = perfect_pred()
    p["camera_projection_model"] = "equisolid"
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Wrong projection model must fail"

    # Wrong clock offset (> 12 s) must fail
    p = perfect_pred()
    p["clock_offset_sec"] += 20.0
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Large clock offset error must fail"

    # Single missed anchored contrail flight must fail (F1 == 1.0 hard gate)
    p = perfect_pred()
    dropped = p["anchored_contrail_forming_flights"].pop()
    del p["anchored_contrail_peak_frames"][dropped]
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Missing even 1 anchored contrail flight must fail"

    # Single bad unanchored entry time (> 30 s) must fail (All-5 hard gate)
    p = perfect_pred()
    p["unanchored_entry_time_sec"]["ANON-03"] += 45.0
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Single failed unanchored entry time must fail"

    # Wrong strongest unanchored track must fail
    p = perfect_pred()
    p["strongest_unanchored_track"] = "ANON-01"
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Wrong strongest unanchored track must fail"

    # Missing key must fail
    p = perfect_pred()
    del p["clock_offset_sec"]
    ok, _ = mod.evaluate(p, GT)
    assert not ok, "Missing key must fail"

    print("All 8 unit tests PASSED for v4 trans-contrail-adsb-attribution-001!")


if __name__ == "__main__":
    main()

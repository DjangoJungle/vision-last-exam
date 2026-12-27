#!/usr/bin/env python3
"""Deterministic offline verifier for trans-contrail-adsb-attribution-001."""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
from pathlib import Path

VALID_PROJECTION_MODELS = {"rectilinear", "equidistant", "equisolid", "stereographic"}


def f1_score(pred: set[str], truth: set[str]) -> float:
    if not pred and not truth:
        return 1.0
    if not pred or not truth:
        return 0.0
    tp = len(pred & truth)
    prec = tp / len(pred)
    rec = tp / len(truth)
    if prec + rec == 0.0:
        return 0.0
    return 2.0 * prec * rec / (prec + rec)


def is_valid_int(val: object) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def is_finite_num(val: object) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def circular_deg_diff(a: float, b: float) -> float:
    diff = (a - b + 180.0) % 360.0 - 180.0
    return abs(diff)


def evaluate(pred: dict, gt: dict) -> tuple[bool, dict]:
    errors: list[str] = []
    checks: dict = {}

    valid_anch_ids = {f"FL-{i:02d}" for i in range(1, int(gt["num_anchored_flights"]) + 1)}
    valid_unanch_ids = {f"ANON-{i:02d}" for i in range(1, int(gt["num_unanchored_tracks"]) + 1)}
    num_frames = int(gt["num_frames"])

    required = [
        "camera_projection_model",
        "camera_focal_length_px",
        "camera_azimuth_offset_deg",
        "clock_offset_sec",
        "anchored_contrail_forming_flights",
        "anchored_non_forming_high_altitude_flights",
        "anchored_contrail_peak_frames",
        "anchored_contrail_forming_mean_altitude_ft",
        "unanchored_entry_time_sec",
        "strongest_unanchored_track",
        "jet_stream_wind_speed_mps",
        "jet_stream_wind_from_radar_azimuth_deg",
    ]
    missing = [k for k in required if k not in pred]
    if missing:
        return False, {"errors": [f"Missing required keys: {missing}"], "checks": checks}

    # 1. Camera radial projection family (exact)
    model_val = pred["camera_projection_model"]
    model_ok = isinstance(model_val, str) and model_val == gt["camera_projection_model"]
    checks["projection_model_exact"] = model_ok
    if not isinstance(model_val, str) or model_val not in VALID_PROJECTION_MODELS:
        errors.append(f"camera_projection_model invalid: {model_val!r}")
    elif not model_ok:
        errors.append(f"camera_projection_model mismatch: got {model_val!r}")

    # 2. Focal length (<= 3.5 px)
    f_val = pred["camera_focal_length_px"]
    if not is_finite_num(f_val) or float(f_val) <= 0.0:
        errors.append(f"camera_focal_length_px invalid: {f_val!r}")
        checks["focal_length_err_px"] = None
    else:
        f_err = abs(float(f_val) - float(gt["camera_focal_length_px"]))
        checks["focal_length_err_px"] = round(f_err, 3)
        if f_err > 3.5:
            errors.append(f"camera_focal_length_px error={f_err:.3f} px > 3.5 px")

    # 3. Camera azimuth yaw offset (<= 1.5 deg)
    phi_val = pred["camera_azimuth_offset_deg"]
    if not is_finite_num(phi_val):
        errors.append(f"camera_azimuth_offset_deg invalid: {phi_val!r}")
        checks["azimuth_offset_err_deg"] = None
    else:
        phi_err = circular_deg_diff(float(phi_val), float(gt["camera_azimuth_offset_deg"]))
        checks["azimuth_offset_err_deg"] = round(phi_err, 3)
        if phi_err > 1.5:
            errors.append(f"camera_azimuth_offset_deg error={phi_err:.3f} deg > 1.5 deg")

    # 4. Radar-to-video clock offset (<= 12.0 s)
    dt_val = pred["clock_offset_sec"]
    if not is_finite_num(dt_val):
        errors.append(f"clock_offset_sec invalid: {dt_val!r}")
        checks["clock_offset_err_sec"] = None
    else:
        dt_err = abs(float(dt_val) - float(gt["clock_offset_sec"]))
        checks["clock_offset_err_sec"] = round(dt_err, 3)
        if dt_err > 12.0:
            errors.append(f"clock_offset_sec error={dt_err:.3f} s > 12.0 s")

    # 5-6. Anchored contrail-forming & non-forming high-altitude sets (EXACT F1 = 1.0 hard gate)
    raw_pos = pred["anchored_contrail_forming_flights"]
    raw_neg_hi = pred["anchored_non_forming_high_altitude_flights"]
    if not isinstance(raw_pos, list) or not all(isinstance(x, str) for x in raw_pos):
        errors.append("anchored_contrail_forming_flights must be a list of strings")
        pos_set: set[str] = set()
    else:
        pos_set = set(raw_pos)
        if len(pos_set) != len(raw_pos):
            errors.append("anchored_contrail_forming_flights contains duplicates")
        bad_ids = pos_set - valid_anch_ids
        if bad_ids:
            errors.append(f"Invalid flight IDs in anchored_contrail_forming_flights: {sorted(bad_ids)}")

    if not isinstance(raw_neg_hi, list) or not all(isinstance(x, str) for x in raw_neg_hi):
        errors.append("anchored_non_forming_high_altitude_flights must be a list of strings")
        neg_hi_set: set[str] = set()
    else:
        neg_hi_set = set(raw_neg_hi)
        if len(neg_hi_set) != len(raw_neg_hi):
            errors.append("anchored_non_forming_high_altitude_flights contains duplicates")
        bad_ids = neg_hi_set - valid_anch_ids
        if bad_ids:
            errors.append(f"Invalid flight IDs in anchored_non_forming_high_altitude_flights: {sorted(bad_ids)}")

    overlap = pos_set & neg_hi_set
    if overlap:
        errors.append(f"Flights listed in both anchored forming and non-forming sets: {sorted(overlap)}")

    gt_pos = set(gt["anchored_contrail_forming_flights"])
    gt_neg_hi = set(gt["anchored_non_forming_high_altitude_flights"])
    pos_f1 = f1_score(pos_set, gt_pos)
    neg_hi_f1 = f1_score(neg_hi_set, gt_neg_hi)
    checks["anchored_contrail_forming_f1"] = round(pos_f1, 4)
    checks["anchored_non_forming_high_alt_f1"] = round(neg_hi_f1, 4)
    if pos_f1 < 1.0:
        errors.append(f"anchored_contrail_forming_flights F1={pos_f1:.4f} < 1.0 (exact match required)")
    if neg_hi_f1 < 1.0:
        errors.append(f"anchored_non_forming_high_altitude_flights F1={neg_hi_f1:.4f} < 1.0 (exact match required)")

    # 7. Anchored per-flight peak frames
    pk_map = pred["anchored_contrail_peak_frames"]
    if not isinstance(pk_map, dict):
        errors.append("anchored_contrail_peak_frames must be a JSON object")
    else:
        if set(pk_map.keys()) != pos_set:
            errors.append("anchored_contrail_peak_frames keys must match anchored_contrail_forming_flights")
        gt_pk_map = gt["anchored_contrail_peak_frames"]
        gt_wins = gt["anchored_transit_windows"]
        matched_ids = sorted(pos_set & gt_pos)
        if not matched_ids:
            errors.append("No matched anchored contrail-forming flights to validate peak frames")
        else:
            abs_errs: list[int] = []
            out_of_win: list[str] = []
            for fid in matched_ids:
                pf = pk_map.get(fid)
                if not is_valid_int(pf) or not (0 <= pf < num_frames):
                    errors.append(f"Invalid peak frame for {fid}: {pf!r}")
                    continue
                f0, f1 = int(gt_wins[fid][0]), int(gt_wins[fid][1])
                if not (f0 - 1 <= pf <= f1 + 2):
                    out_of_win.append(f"{fid} (got {pf}, expected transit [{f0 - 1}, {f1 + 2}])")
                abs_errs.append(abs(pf - int(gt_pk_map[fid])))
            if out_of_win:
                errors.append(f"Anchored peak frames outside transit window: {out_of_win}")
            if abs_errs:
                med_err = float(statistics.median(abs_errs))
                checks["anchored_peak_frames_median_err"] = med_err
                checks["anchored_peak_frames_max_err"] = int(max(abs_errs))
                if med_err > 3.0:
                    errors.append(f"Median anchored peak frame error={med_err:.1f} > 3.0 frames")

    # 8. Mean altitude across anchored contrail-forming flights
    mean_alt = pred["anchored_contrail_forming_mean_altitude_ft"]
    if not is_finite_num(mean_alt):
        errors.append(f"anchored_contrail_forming_mean_altitude_ft invalid: {mean_alt!r}")
        checks["anchored_mean_altitude_err_ft"] = None
    else:
        alt_err = abs(float(mean_alt) - float(gt["anchored_contrail_forming_mean_altitude_ft"]))
        checks["anchored_mean_altitude_err_ft"] = round(alt_err, 2)
        if alt_err > 200.0:
            errors.append(f"anchored_contrail_forming_mean_altitude_ft error={alt_err:.1f} ft > 200.0 ft")

    # 9. Unanchored global temporal matching + dry decoy rejection (exact null on decoys, <= 30 s on forming tracks)
    unanch_map = pred["unanchored_entry_time_sec"]
    gt_unanch = gt["unanchored_entry_time_sec"]
    if not isinstance(unanch_map, dict):
        errors.append("unanchored_entry_time_sec must be a JSON object")
    else:
        if set(unanch_map.keys()) != valid_unanch_ids:
            errors.append(f"unanchored_entry_time_sec keys must match {sorted(valid_unanch_ids)}")
        per_track_err: dict[str, float | str | None] = {}
        failed_tracks: list[str] = []
        decoy_correct = 0
        decoy_total = 0
        pos_errs: list[float] = []
        for tid in sorted(valid_unanch_ids):
            val = unanch_map.get(tid)
            gt_v = gt_unanch[tid]
            if gt_v is None:
                decoy_total += 1
                if val is None:
                    decoy_correct += 1
                    per_track_err[tid] = "decoy_ok"
                else:
                    per_track_err[tid] = f"false_pos({val!r})"
                    failed_tracks.append(f"{tid}(decoy must be null, got {val!r})")
            else:
                if val is None or not is_finite_num(val) or not (-30.0 <= float(val) <= 7200.0):
                    per_track_err[tid] = None
                    failed_tracks.append(f"{tid}(expected ~{gt_v}, got {val!r})")
                    continue
                err_s = abs(float(val) - float(gt_v))
                per_track_err[tid] = round(err_s, 2)
                pos_errs.append(err_s)
                if err_s > 30.0:
                    failed_tracks.append(f"{tid}(err={err_s:.1f}s > 30.0s)")
        checks["unanchored_entry_status"] = per_track_err
        checks["unanchored_decoy_exact"] = decoy_correct == decoy_total
        checks["unanchored_pos_max_err_sec"] = round(max(pos_errs), 2) if pos_errs else None
        if failed_tracks:
            errors.append(f"Unanchored matching/decoy gate failed: {failed_tracks}")

    # 10. Strongest unanchored contrail track (exact)
    strongest = pred["strongest_unanchored_track"]
    strongest_ok = isinstance(strongest, str) and strongest == gt["strongest_unanchored_track"]
    checks["strongest_unanchored_track_exact"] = strongest_ok
    if not isinstance(strongest, str) or strongest not in valid_unanch_ids:
        errors.append(f"strongest_unanchored_track invalid: {strongest!r}")
    elif not strongest_ok:
        errors.append(f"strongest_unanchored_track mismatch: got {strongest!r}")

    # 11. Upper-level jet-stream wind speed (<= 8.0 m/s)
    wspd = pred["jet_stream_wind_speed_mps"]
    if not is_finite_num(wspd) or float(wspd) <= 0.0:
        errors.append(f"jet_stream_wind_speed_mps invalid: {wspd!r}")
        checks["wind_speed_err_mps"] = None
    else:
        wspd_err = abs(float(wspd) - float(gt["jet_stream_wind_speed_mps"]))
        checks["wind_speed_err_mps"] = round(wspd_err, 2)
        if wspd_err > 8.0:
            errors.append(f"jet_stream_wind_speed_mps error={wspd_err:.2f} m/s > 8.0 m/s")

    # 12. Upper-level jet-stream wind-from radar azimuth (<= 15.0 deg)
    wdir = pred["jet_stream_wind_from_radar_azimuth_deg"]
    if not is_finite_num(wdir):
        errors.append(f"jet_stream_wind_from_radar_azimuth_deg invalid: {wdir!r}")
        checks["wind_dir_err_deg"] = None
    else:
        wdir_err = circular_deg_diff(float(wdir), float(gt["jet_stream_wind_from_radar_azimuth_deg"]))
        checks["wind_dir_err_deg"] = round(wdir_err, 2)
        if wdir_err > 15.0:
            errors.append(f"jet_stream_wind_from_radar_azimuth_deg error={wdir_err:.2f} deg > 15.0 deg")

    return len(errors) == 0, {"checks": checks, "errors": errors}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gt", type=Path, default=Path("/tests/gt.json"))
    parser.add_argument("--pred", type=Path, default=Path("/workspace/answer.json"))
    parser.add_argument("--reward", type=Path, default=Path("/logs/verifier/reward.txt"))
    parser.add_argument("--report", type=Path, default=Path("/logs/verifier/report.json"))
    args = parser.parse_args()

    args.reward.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    gt = json.loads(args.gt.read_text(encoding="utf-8"))

    if not args.pred.exists():
        args.reward.write_text("0\n", encoding="utf-8")
        args.report.write_text(
            json.dumps({"task_id": gt["task_id"], "passed": False, "errors": [f"Missing {args.pred}"]}, indent=2) + "\n",
            encoding="utf-8",
        )
        return 0

    try:
        pred = json.loads(args.pred.read_text(encoding="utf-8"))
        if not isinstance(pred, dict):
            raise ValueError("Top-level JSON must be an object")
    except Exception as exc:
        args.reward.write_text("0\n", encoding="utf-8")
        args.report.write_text(
            json.dumps({"task_id": gt["task_id"], "passed": False, "errors": [f"Invalid JSON: {exc}"]}, indent=2) + "\n",
            encoding="utf-8",
        )
        return 0

    passed, details = evaluate(pred, gt)
    args.reward.write_text("1\n" if passed else "0\n", encoding="utf-8")
    args.report.write_text(
        json.dumps({"task_id": gt["task_id"], "passed": passed, **details}, indent=2) + "\n",
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())

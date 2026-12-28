#!/usr/bin/env python3
"""Offline deterministic binary verifier for ind-wafer-sem-metrology-001."""

from __future__ import annotations

import argparse
from decimal import Decimal, InvalidOperation
import json
import math
from pathlib import Path
from typing import Any

AREA_REL_TOL = Decimal("0.04")
CENTROID_TOL_PX = Decimal("4.5")
PER_DIE_CENTROID_TOL_PX = Decimal("5.0")
CRITICAL_CENTROID_TOL_PX = Decimal("8.0")
CRACK_ANGLE_TOL_DEG = Decimal("2.0")
SCRATCH_ANGLE_TOL_DEG = Decimal("3.0")


def to_finite_decimal(val: Any) -> Decimal | None:
    """Convert a JSON numeric value to an exact finite Decimal, rejecting bools, NaN/Inf, and float-overflowing values."""
    if isinstance(val, bool):
        return None
    if isinstance(val, Decimal):
        d = val
    elif isinstance(val, int):
        try:
            d = Decimal(val)
        except (InvalidOperation, ValueError, OverflowError):
            return None
    elif isinstance(val, float):
        if not math.isfinite(val):
            return None
        try:
            d = Decimal(str(val))
        except (InvalidOperation, ValueError):
            return None
    else:
        return None

    if not d.is_finite():
        return None
    try:
        if not math.isfinite(float(d)):
            return None
    except (OverflowError, ValueError):
        return None
    return d


def f1_score(pred: set[str], gold: set[str]) -> float:
    if not pred and not gold:
        return 1.0
    if not pred or not gold:
        return 0.0
    tp = len(pred & gold)
    return 2.0 * tp / (len(pred) + len(gold))


def axial_angle_diff_deg(a: Decimal, b: Decimal) -> Decimal:
    diff = abs(a - b)
    return min(diff, Decimal(180) - diff)


def validate_id_list(
    pred: dict[str, Any], key: str, valid_ids: set[str], errors: list[str]
) -> set[str] | None:
    raw = pred.get(key)
    if not isinstance(raw, list) or not all(isinstance(x, str) for x in raw):
        errors.append(f"{key} must be a list of die ID strings")
        return None
    if len(set(raw)) != len(raw):
        errors.append(f"{key} contains duplicate die IDs")
        return None
    id_set = set(raw)
    unknown = id_set - valid_ids
    if unknown:
        errors.append(f"{key} contains invalid die IDs: {sorted(unknown)[:5]}")
        return None
    if raw != sorted(raw):
        errors.append(f"{key} must be sorted lexicographically")
        return None
    return id_set


def check_angles(
    pred: dict[str, Any],
    key: str,
    gt_map: dict[str, Any],
    tol: Decimal,
    errors: list[str],
) -> tuple[bool, float | None]:
    raw = pred.get(key)
    if not isinstance(raw, dict):
        errors.append(f"{key} must be a JSON object")
        return False, None
    ok = True
    extra = set(raw.keys()) - set(gt_map.keys())
    if extra:
        ok = False
        errors.append(f"{key} contains unexpected extra keys: {sorted(extra)[:5]}")
    errs: list[Decimal] = []
    for cid, gt_a in gt_map.items():
        pa = to_finite_decimal(raw.get(cid))
        ga = to_finite_decimal(gt_a)
        if pa is None or ga is None:
            ok = False
            errors.append(f"{key}[{cid!r}] missing or non-representable number")
            continue
        if not (Decimal(0) <= pa < Decimal(180)):
            ok = False
            errors.append(f"{key}[{cid!r}]={pa} out of required range [0, 180)")
            continue
        err = axial_angle_diff_deg(pa, ga)
        errs.append(err)
        if err > tol:
            ok = False
    max_err = round(float(max(errs)), 3) if errs and len(errs) == len(gt_map) else None
    return ok, max_err


def check_centroids(
    pred: dict[str, Any],
    key: str,
    gt_map: dict[str, list[Any]],
    tol: Decimal,
    errors: list[str],
) -> tuple[bool, float | None]:
    raw = pred.get(key)
    if not isinstance(raw, dict):
        errors.append(f"{key} must be a JSON object")
        return False, None
    ok = True
    extra = set(raw.keys()) - set(gt_map.keys())
    if extra:
        ok = False
        errors.append(f"{key} contains unexpected extra keys: {sorted(extra)[:5]}")
    errs: list[float] = []
    tol_sq = tol * tol
    for cid, gxy in gt_map.items():
        pxy = raw.get(cid)
        if not (isinstance(pxy, list) and len(pxy) == 2):
            ok = False
            errors.append(f"{key}[{cid!r}] missing or invalid [x, y]")
            continue
        px = to_finite_decimal(pxy[0])
        py = to_finite_decimal(pxy[1])
        gx = to_finite_decimal(gxy[0])
        gy = to_finite_decimal(gxy[1])
        if px is None or py is None or gx is None or gy is None:
            ok = False
            errors.append(f"{key}[{cid!r}] contains non-representable coordinate")
            continue
        dx = px - gx
        dy = py - gy
        dist_sq = dx * dx + dy * dy
        errs.append(math.hypot(float(dx), float(dy)))
        if dist_sq > tol_sq:
            ok = False
    max_err = round(max(errs), 3) if errs and len(errs) == len(gt_map) else None
    return ok, max_err


def evaluate(gt: dict[str, Any], pred: Any) -> tuple[int, dict[str, Any]]:
    report: dict[str, Any] = {
        "task_id": gt["task_id"],
        "passed": False,
        "checks": {},
        "errors": [],
    }

    if not isinstance(pred, dict):
        report["errors"].append("prediction root must be a JSON object")
        return 0, report

    expected_top_keys = {
        "clean_die_ids",
        "through_crack_die_ids",
        "through_crack_orientations_deg",
        "surface_scratch_die_ids",
        "surface_scratch_orientations_deg",
        "charred_burn_die_ids",
        "charred_burn_centroids_xy",
        "micro_defect_die_ids",
        "micro_defect_centroids_xy",
        "moderate_particle_die_ids",
        "moderate_pit_die_ids",
        "critical_reject_ids",
        "critical_reject_relief",
        "critical_reject_centroids_xy",
        "top3_critical_die_ids_descending",
        "total_defective_dies",
        "largest_defect_die_id",
        "largest_defect_area_px",
        "largest_defect_centroid_xy",
        "critical_group_mean_area_px",
    }
    extra_top = set(pred.keys()) - expected_top_keys
    if extra_top:
        report["errors"].append(f"Unexpected extra top-level keys: {sorted(extra_top)}")

    valid_ids = {f"die_{i:03d}" for i in range(1, int(gt["image_count"]) + 1)}

    cat_keys = [
        "clean_die_ids",
        "through_crack_die_ids",
        "surface_scratch_die_ids",
        "charred_burn_die_ids",
        "micro_defect_die_ids",
        "moderate_particle_die_ids",
        "moderate_pit_die_ids",
        "critical_reject_ids",
    ]
    pred_sets: dict[str, set[str] | None] = {
        k: validate_id_list(pred, k, valid_ids, report["errors"]) for k in cat_keys
    }

    for i in range(len(cat_keys)):
        for j in range(i + 1, len(cat_keys)):
            k1, k2 = cat_keys[i], cat_keys[j]
            s1, s2 = pred_sets[k1], pred_sets[k2]
            if s1 is not None and s2 is not None and (s1 & s2):
                report["errors"].append(f"{k1} and {k2} must be disjoint")

    if all(pred_sets[k] is not None for k in cat_keys):
        union_all = set().union(*(pred_sets[k] for k in cat_keys if pred_sets[k] is not None))
        if union_all != valid_ids:
            report["errors"].append(
                f"Eight category sets must partition all {len(valid_ids)} dies (covered {len(union_all)})"
            )

    exact_flags: dict[str, bool] = {}
    f1_scores: dict[str, float] = {}
    for k in cat_keys:
        gold = set(gt[k])
        ps = pred_sets[k]
        f1 = f1_score(ps, gold) if ps is not None else 0.0
        f1_scores[k] = round(f1, 4)
        exact_flags[k] = ps == gold

    crack_angles_ok, max_crack_angle_err = check_angles(
        pred, "through_crack_orientations_deg", gt["through_crack_orientations_deg"], CRACK_ANGLE_TOL_DEG, report["errors"]
    )
    scratch_angles_ok, max_scratch_angle_err = check_angles(
        pred, "surface_scratch_orientations_deg", gt["surface_scratch_orientations_deg"], SCRATCH_ANGLE_TOL_DEG, report["errors"]
    )

    burn_xy_ok, max_burn_err = check_centroids(
        pred, "charred_burn_centroids_xy", gt["charred_burn_centroids_xy"], PER_DIE_CENTROID_TOL_PX, report["errors"]
    )
    micro_xy_ok, max_micro_err = check_centroids(
        pred, "micro_defect_centroids_xy", gt["micro_defect_centroids_xy"], PER_DIE_CENTROID_TOL_PX, report["errors"]
    )
    crit_xy_ok, max_crit_xy_err = check_centroids(
        pred, "critical_reject_centroids_xy", gt["critical_reject_centroids_xy"], CRITICAL_CENTROID_TOL_PX, report["errors"]
    )

    # Critical-reject 3D relief classification
    gt_crit_rel: dict[str, str] = gt["critical_reject_relief"]
    pred_crit_rel = pred.get("critical_reject_relief")
    crit_rel_ok = False
    crit_rel_acc = 0.0
    if not isinstance(pred_crit_rel, dict):
        report["errors"].append("critical_reject_relief must be a JSON object")
    else:
        extra_rel = set(pred_crit_rel.keys()) - set(gt_crit_rel.keys())
        if extra_rel:
            report["errors"].append(f"critical_reject_relief contains unexpected extra keys: {sorted(extra_rel)[:5]}")
        correct = sum(1 for k, v in gt_crit_rel.items() if pred_crit_rel.get(k) == v)
        crit_rel_acc = round(correct / len(gt_crit_rel), 4) if gt_crit_rel else 1.0
        crit_rel_ok = (correct == len(gt_crit_rel)) and (set(pred_crit_rel.keys()) == set(gt_crit_rel.keys()))

    # Top-3 critical rejects ordered descending by area
    pred_top3 = pred.get("top3_critical_die_ids_descending")
    top3_ok = isinstance(pred_top3, list) and pred_top3 == gt["top3_critical_die_ids_descending"]
    if not isinstance(pred_top3, list) or not all(isinstance(x, str) for x in pred_top3):
        report["errors"].append("top3_critical_die_ids_descending must be a list of 3 die ID strings")

    # Total defective count
    pred_total_def = pred.get("total_defective_dies")
    total_def_ok = (
        isinstance(pred_total_def, int)
        and not isinstance(pred_total_def, bool)
        and pred_total_def == int(gt["total_defective_dies"])
    )
    if not isinstance(pred_total_def, int) or isinstance(pred_total_def, bool):
        report["errors"].append("total_defective_dies must be an integer")

    # Largest defect ID
    pred_largest_id = pred.get("largest_defect_die_id")
    largest_id_ok = isinstance(pred_largest_id, str) and pred_largest_id == gt["largest_defect_die_id"]
    if not isinstance(pred_largest_id, str):
        report["errors"].append("largest_defect_die_id must be a string")

    # Largest defect area (exact Decimal inclusive <= 4.0% comparison)
    pred_largest_area = to_finite_decimal(pred.get("largest_defect_area_px"))
    gt_largest_area = to_finite_decimal(gt["largest_defect_area_px"])
    assert gt_largest_area is not None and gt_largest_area > 0
    if pred_largest_area is not None and pred_largest_area > 0:
        largest_area_diff = abs(pred_largest_area - gt_largest_area)
        largest_area_rel_err: float | None = float(largest_area_diff / gt_largest_area)
        largest_area_ok = largest_area_diff <= AREA_REL_TOL * gt_largest_area
    else:
        largest_area_rel_err = None
        largest_area_ok = False
        report["errors"].append("largest_defect_area_px must be a positive representable number")

    # Largest defect centroid (exact Decimal squared-distance comparison)
    pred_centroid = pred.get("largest_defect_centroid_xy")
    gt_cx = to_finite_decimal(gt["largest_defect_centroid_xy"][0])
    gt_cy = to_finite_decimal(gt["largest_defect_centroid_xy"][1])
    assert gt_cx is not None and gt_cy is not None
    if isinstance(pred_centroid, list) and len(pred_centroid) == 2:
        px = to_finite_decimal(pred_centroid[0])
        py = to_finite_decimal(pred_centroid[1])
    else:
        px = py = None
    if px is not None and py is not None:
        dx = px - gt_cx
        dy = py - gt_cy
        centroid_err_px: float | None = math.hypot(float(dx), float(dy))
        centroid_ok = (dx * dx + dy * dy) <= (CENTROID_TOL_PX * CENTROID_TOL_PX)
    else:
        centroid_err_px = None
        centroid_ok = False
        report["errors"].append("largest_defect_centroid_xy must be a 2-element [x, y] list of representable numbers")

    # Critical group mean area (exact Decimal inclusive <= 4.0% comparison)
    pred_crit_mean = to_finite_decimal(pred.get("critical_group_mean_area_px"))
    gt_crit_mean = to_finite_decimal(gt["critical_group_mean_area_px"])
    assert gt_crit_mean is not None and gt_crit_mean > 0
    if pred_crit_mean is not None and pred_crit_mean > 0:
        crit_mean_diff = abs(pred_crit_mean - gt_crit_mean)
        crit_mean_rel_err: float | None = float(crit_mean_diff / gt_crit_mean)
        crit_mean_ok = crit_mean_diff <= AREA_REL_TOL * gt_crit_mean
    else:
        crit_mean_rel_err = None
        crit_mean_ok = False
        report["errors"].append("critical_group_mean_area_px must be a positive representable number")

    report["checks"] = {
        **{f"{k}_exact": exact_flags[k] for k in cat_keys},
        **{f"{k}_f1": f1_scores[k] for k in cat_keys},
        "through_crack_angles_ok": crack_angles_ok,
        "through_crack_max_angle_err_deg": max_crack_angle_err,
        "surface_scratch_angles_ok": scratch_angles_ok,
        "surface_scratch_max_angle_err_deg": max_scratch_angle_err,
        "charred_burn_centroids_ok": burn_xy_ok,
        "charred_burn_max_centroid_err_px": max_burn_err,
        "micro_defect_centroids_ok": micro_xy_ok,
        "micro_defect_max_centroid_err_px": max_micro_err,
        "critical_reject_centroids_ok": crit_xy_ok,
        "critical_reject_max_centroid_err_px": max_crit_xy_err,
        "critical_reject_relief_ok": crit_rel_ok,
        "critical_reject_relief_acc": crit_rel_acc,
        "top3_critical_exact": top3_ok,
        "total_defective_exact": total_def_ok,
        "largest_id_exact": largest_id_ok,
        "largest_area_rel_err": round(largest_area_rel_err, 5) if largest_area_rel_err is not None else None,
        "largest_area_ok": largest_area_ok,
        "centroid_err_px": round(centroid_err_px, 3) if centroid_err_px is not None else None,
        "centroid_ok": centroid_ok,
        "critical_mean_area_rel_err": round(crit_mean_rel_err, 5) if crit_mean_rel_err is not None else None,
        "critical_mean_area_ok": crit_mean_ok,
    }

    all_passed = (
        not report["errors"]
        and all(exact_flags.values())
        and crack_angles_ok
        and scratch_angles_ok
        and burn_xy_ok
        and micro_xy_ok
        and crit_xy_ok
        and crit_rel_ok
        and top3_ok
        and total_def_ok
        and largest_id_ok
        and largest_area_ok
        and centroid_ok
        and crit_mean_ok
    )
    report["passed"] = all_passed
    return (1 if all_passed else 0), report


def _strict_object_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    seen_norm: set[str] = set()
    for k, v in pairs:
        norm = k.strip()
        if k in out or norm in seen_norm:
            raise ValueError(f"Duplicate or whitespace-colliding JSON key: {k!r}")
        seen_norm.add(norm)
        out[k] = v
    return out


def load_json_strict(text: str) -> Any:
    return json.loads(
        text,
        object_pairs_hook=_strict_object_pairs_hook,
        parse_float=Decimal,
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gt", required=True)
    parser.add_argument("--pred", required=True)
    parser.add_argument("--reward", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    gt = json.loads(Path(args.gt).read_text(encoding="utf-8"), parse_float=Decimal)
    pred_path = Path(args.pred)

    if not pred_path.is_file():
        reward = 0
        report = {
            "task_id": gt["task_id"],
            "passed": False,
            "errors": [f"prediction file missing: {pred_path}"],
            "checks": {},
        }
    else:
        try:
            pred = load_json_strict(pred_path.read_text(encoding="utf-8"))
        except Exception as exc:
            reward = 0
            report = {
                "task_id": gt["task_id"],
                "passed": False,
                "errors": [f"invalid JSON in {pred_path}: {exc}"],
                "checks": {},
            }
        else:
            reward, report = evaluate(gt, pred)

    Path(args.reward).write_text(f"{reward}\n", encoding="utf-8")
    Path(args.report).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

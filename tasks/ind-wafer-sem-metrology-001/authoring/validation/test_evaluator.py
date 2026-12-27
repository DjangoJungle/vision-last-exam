#!/usr/bin/env python3
"""Unit tests for ind-wafer-sem-metrology-001 offline verifier (v6)."""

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
        "clean_die_ids": list(GT["clean_die_ids"]),
        "through_crack_die_ids": list(GT["through_crack_die_ids"]),
        "through_crack_orientations_deg": dict(GT["through_crack_orientations_deg"]),
        "surface_scratch_die_ids": list(GT["surface_scratch_die_ids"]),
        "surface_scratch_orientations_deg": dict(GT["surface_scratch_orientations_deg"]),
        "charred_burn_die_ids": list(GT["charred_burn_die_ids"]),
        "charred_burn_centroids_xy": {k: list(v) for k, v in GT["charred_burn_centroids_xy"].items()},
        "micro_defect_die_ids": list(GT["micro_defect_die_ids"]),
        "micro_defect_centroids_xy": {k: list(v) for k, v in GT["micro_defect_centroids_xy"].items()},
        "moderate_particle_die_ids": list(GT["moderate_particle_die_ids"]),
        "moderate_pit_die_ids": list(GT["moderate_pit_die_ids"]),
        "critical_reject_ids": list(GT["critical_reject_ids"]),
        "critical_reject_relief": dict(GT["critical_reject_relief"]),
        "critical_reject_centroids_xy": {k: list(v) for k, v in GT["critical_reject_centroids_xy"].items()},
        "top3_critical_die_ids_descending": list(GT["top3_critical_die_ids_descending"]),
        "total_defective_dies": GT["total_defective_dies"],
        "largest_defect_die_id": GT["largest_defect_die_id"],
        "largest_defect_area_px": GT["largest_defect_area_px"],
        "largest_defect_centroid_xy": list(GT["largest_defect_centroid_xy"]),
        "critical_group_mean_area_px": GT["critical_group_mean_area_px"],
    }


def main() -> None:
    rew, rep = mod.evaluate(GT, perfect_pred())
    assert rew == 1, f"Exact GT should pass: {rep}"

    # Swapping 1 moderate particle and 1 moderate pit must fail
    p = perfect_pred()
    p["moderate_particle_die_ids"][0], p["moderate_pit_die_ids"][0] = (
        p["moderate_pit_die_ids"][0],
        p["moderate_particle_die_ids"][0],
    )
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Swapping convex particle and concave pit must fail"

    # Bad critical area (> 4.0% relative error) must fail
    p = perfect_pred()
    p["largest_defect_area_px"] = int(round(GT["largest_defect_area_px"] * 1.06))
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Critical area error > 4.0% must fail"

    # Bad surface scratch orientation (> 3.0 deg) must fail
    p = perfect_pred()
    first_scr = next(iter(p["surface_scratch_orientations_deg"]))
    p["surface_scratch_orientations_deg"][first_scr] = (p["surface_scratch_orientations_deg"][first_scr] + 8.0) % 180.0
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Bad scratch orientation must fail"

    # Bad top-3 critical ranking must fail
    p = perfect_pred()
    p["top3_critical_die_ids_descending"] = list(reversed(p["top3_critical_die_ids_descending"]))
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Wrong top-3 critical ranking must fail"

    # Extra keys in angle/centroid/relief mappings or top-level JSON must be rejected
    p = perfect_pred()
    p["through_crack_orientations_deg"]["die_999"] = 45.0
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Extra key in through_crack_orientations_deg must fail"

    p = perfect_pred()
    p["micro_defect_centroids_xy"]["die_999"] = [100.0, 100.0]
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Extra key in micro_defect_centroids_xy must fail"

    p = perfect_pred()
    p["unexpected_extra_field"] = 123
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Extra top-level key must fail"

    # Duplicate or whitespace-colliding JSON keys must be rejected by strict loader
    for bad_json in ['{"a": 1, "a": 2}', '{"a": 1, " a ": 2}']:
        try:
            mod.load_json_strict(bad_json)
            raise AssertionError(f"Expected ValueError for {bad_json}")
        except ValueError:
            pass

    print("All 9 unit tests PASSED for v6 ind-wafer-sem-metrology-001!")


if __name__ == "__main__":
    main()

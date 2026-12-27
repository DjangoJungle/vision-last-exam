#!/usr/bin/env python3
"""Unit tests for ind-wafer-sem-metrology-001 offline verifier."""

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
        "linear_crack_die_ids": list(GT["linear_crack_die_ids"]),
        "linear_crack_orientations_deg": dict(GT["linear_crack_orientations_deg"]),
        "micro_defect_die_ids": list(GT["micro_defect_die_ids"]),
        "moderate_particle_die_ids": list(GT["moderate_particle_die_ids"]),
        "moderate_pit_die_ids": list(GT["moderate_pit_die_ids"]),
        "critical_reject_ids": list(GT["critical_reject_ids"]),
        "total_defective_dies": GT["total_defective_dies"],
        "largest_defect_die_id": GT["largest_defect_die_id"],
        "largest_defect_area_px": GT["largest_defect_area_px"],
        "largest_defect_centroid_xy": list(GT["largest_defect_centroid_xy"]),
        "critical_group_mean_area_px": GT["critical_group_mean_area_px"],
    }


def main() -> None:
    rew, rep = mod.evaluate(GT, perfect_pred())
    assert rew == 1, f"Exact GT should pass: {rep}"

    # Swap 1 moderate particle and 1 moderate pit -> MUST FAIL (F1 == 1.0 hard gate!)
    p = perfect_pred()
    p_id = p["moderate_particle_die_ids"].pop()
    v_id = p["moderate_pit_die_ids"].pop()
    p["moderate_particle_die_ids"].append(v_id)
    p["moderate_pit_die_ids"].append(p_id)
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Swapping even 1 particle and 1 pit must fail"

    # Drop 1 micro-defect into moderate_particle -> MUST FAIL
    p = perfect_pred()
    m_id = p["micro_defect_die_ids"].pop()
    p["moderate_particle_die_ids"].append(m_id)
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Misclassifying even 1 micro defect must fail"

    # Crack angle off by 3.0 deg (> 2.0 deg) -> MUST FAIL
    p = perfect_pred()
    first_crack = GT["linear_crack_die_ids"][0]
    p["linear_crack_orientations_deg"][first_crack] = (GT["linear_crack_orientations_deg"][first_crack] + 3.0) % 180.0
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Crack angle error > 2.0 deg must fail"

    # Within-tolerance metrology should pass
    p = perfect_pred()
    p["largest_defect_area_px"] = int(round(GT["largest_defect_area_px"] * 1.04))
    p["largest_defect_centroid_xy"] = [GT["largest_defect_centroid_xy"][0] + 3.0, GT["largest_defect_centroid_xy"][1] - 2.0]
    p["critical_group_mean_area_px"] = round(GT["critical_group_mean_area_px"] * 0.96, 1)
    rew, rep = mod.evaluate(GT, p)
    assert rew == 1, f"Within-tolerance metrology should pass: {rep}"

    print("All 5 unit tests PASSED for v4 ind-wafer-sem-metrology-001!")


if __name__ == "__main__":
    main()

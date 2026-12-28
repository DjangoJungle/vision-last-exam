#!/usr/bin/env python3
"""Unit and CLI regression tests for ind-wafer-sem-metrology-001 offline verifier."""

from __future__ import annotations

from decimal import Decimal
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile

TASK_DIR = Path(__file__).resolve().parents[2]
EVAL_PY = TASK_DIR / "tests/evaluate.py"
GT_PATH = TASK_DIR / "tests/gt.json"
GT = json.loads(GT_PATH.read_text(encoding="utf-8"), parse_float=Decimal)

spec = importlib.util.spec_from_file_location("vle_eval", EVAL_PY)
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


def run_cli(pred_json_text: str) -> tuple[int, int, dict]:
    with tempfile.TemporaryDirectory() as tmp:
        tmp_p = Path(tmp)
        pred_p = tmp_p / "answer.json"
        rew_p = tmp_p / "reward.txt"
        rep_p = tmp_p / "report.json"
        pred_p.write_text(pred_json_text, encoding="utf-8")
        proc = subprocess.run(
            [
                sys.executable,
                str(EVAL_PY),
                "--gt",
                str(GT_PATH),
                "--pred",
                str(pred_p),
                "--reward",
                str(rew_p),
                "--report",
                str(rep_p),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, f"evaluate.py crashed (rc={proc.returncode}): {proc.stderr}"
        assert rew_p.is_file() and rew_p.read_text(encoding="utf-8").strip() in {"0", "1"}
        return proc.returncode, int(rew_p.read_text(encoding="utf-8").strip()), json.loads(rep_p.read_text(encoding="utf-8"))


def to_json_text(obj: dict) -> str:
    def _default(x):
        if isinstance(x, Decimal):
            return float(x)
        raise TypeError(type(x))

    return json.dumps(obj, default=_default)


def main() -> None:
    # 1. Exact GT passes
    rew, rep = mod.evaluate(GT, perfect_pred())
    assert rew == 1, f"Exact GT should pass: {rep}"

    # 2. Swapping 1 moderate particle and 1 moderate pit must fail
    p = perfect_pred()
    p["moderate_particle_die_ids"][0], p["moderate_pit_die_ids"][0] = (
        p["moderate_pit_die_ids"][0],
        p["moderate_particle_die_ids"][0],
    )
    p["moderate_particle_die_ids"].sort()
    p["moderate_pit_die_ids"].sort()
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Swapping convex particle and concave pit must fail"

    # 3. Bad critical area (> 4.0% relative error) must fail
    p = perfect_pred()
    p["largest_defect_area_px"] = int(round(float(GT["largest_defect_area_px"]) * 1.06))
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Critical area error > 4.0% must fail"

    # 4. Bad surface scratch orientation (> 3.0 deg) must fail
    p = perfect_pred()
    first_scr = next(iter(p["surface_scratch_orientations_deg"]))
    p["surface_scratch_orientations_deg"][first_scr] = (p["surface_scratch_orientations_deg"][first_scr] + Decimal("8.0")) % Decimal(180)
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Bad scratch orientation must fail"

    # 5. Bad top-3 critical ranking must fail
    p = perfect_pred()
    p["top3_critical_die_ids_descending"] = list(reversed(p["top3_critical_die_ids_descending"]))
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Wrong top-3 critical ranking must fail"

    # 6-8. Extra keys in nested mappings or top-level JSON must be rejected
    p = perfect_pred()
    p["through_crack_orientations_deg"]["die_999"] = Decimal("45.0")
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Extra key in through_crack_orientations_deg must fail"

    p = perfect_pred()
    p["micro_defect_centroids_xy"]["die_999"] = [Decimal("100.0"), Decimal("100.0")]
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Extra key in micro_defect_centroids_xy must fail"

    p = perfect_pred()
    p["unexpected_extra_field"] = 123
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Extra top-level key must fail"

    # 9. Duplicate or whitespace-colliding JSON keys must be rejected
    for bad_json in ['{"a": 1, "a": 2}', '{"a": 1, " a ": 2}']:
        try:
            mod.load_json_strict(bad_json)
            raise AssertionError(f"Expected ValueError for {bad_json}")
        except ValueError:
            pass

    # 10. Regression test: huge unrepresentable integer (10**350) must NOT crash with OverflowError (exit 0, reward 0)
    base_txt = to_json_text(perfect_pred())
    huge_txt = base_txt.replace('"die_001": 91.49', f'"die_001": 1{"0" * 350}')
    _, rew, rep = run_cli(huge_txt)
    assert rew == 0 and rep["errors"], f"Huge integer should fail cleanly with exit 0 & reward 0: {rep}"

    # Also test huge integer in scalar area field and centroid field
    huge_area_txt = base_txt.replace('"largest_defect_area_px": 53410', f'"largest_defect_area_px": 1{"0" * 350}')
    _, rew, rep = run_cli(huge_area_txt)
    assert rew == 0 and rep["errors"], f"Huge integer in area should fail cleanly: {rep}"

    # 11. Regression test: exact inclusive <= 4.0% limits & immediate neighbors for critical_group_mean_area_px (GT=23755.6)
    # Exact lower = 22805.376, exact upper = 24705.824
    for val_str, expected_rew in [
        ("22805.376", 1),
        ("22805.375999", 0),
        ("24705.824", 1),
        ("24705.824001", 0),
    ]:
        t = base_txt.replace('"critical_group_mean_area_px": 23755.6', f'"critical_group_mean_area_px": {val_str}')
        _, rew, rep = run_cli(t)
        assert rew == expected_rew, f"critical_group_mean_area_px={val_str}: expected {expected_rew}, got {rew} ({rep['checks'].get('critical_mean_area_ok')})"

    # 12. Regression test: exact inclusive <= 4.0% limits & immediate neighbors for largest_defect_area_px (GT=53410)
    # Exact lower = 51273.6, exact upper = 55546.4
    for val_str, expected_rew in [
        ("51273.6", 1),
        ("51273.5999", 0),
        ("55546.4", 1),
        ("55546.4001", 0),
    ]:
        t = base_txt.replace('"largest_defect_area_px": 53410', f'"largest_defect_area_px": {val_str}')
        _, rew, rep = run_cli(t)
        assert rew == expected_rew, f"largest_defect_area_px={val_str}: expected {expected_rew}, got {rew}"

    # 13. Regression test: angle outside [0, 180) (e.g. 271.49, 180.0, -1.0) must be rejected per instruction.md:36
    for bad_ang in ["271.49", "180.0", "-88.51"]:
        t = base_txt.replace('"die_001": 91.49', f'"die_001": {bad_ang}')
        _, rew, rep = run_cli(t)
        assert rew == 0 and rep["errors"], f"Out-of-range angle {bad_ang} must be rejected: {rep}"

    # 14. Regression test: unsorted category die ID list (e.g. reversed clean_die_ids) must be rejected per instruction.md:103
    p = perfect_pred()
    p["clean_die_ids"] = list(reversed(p["clean_die_ids"]))
    _, rew, rep = run_cli(to_json_text(p))
    assert rew == 0 and rep["errors"], f"Reversed clean_die_ids must be rejected: {rep}"

    print("All 14 unit & CLI regression tests PASSED for ind-wafer-sem-metrology-001!")


if __name__ == "__main__":
    main()

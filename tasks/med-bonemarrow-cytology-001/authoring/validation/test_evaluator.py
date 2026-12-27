#!/usr/bin/env python3
"""Unit tests for med-bonemarrow-cytology-001 offline verifier."""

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
        "cell_class_by_smear": dict(GT["cell_class_by_smear"]),
        "immature_myeloid_alert_ids": list(GT["immature_myeloid_alert_ids"]),
    }


def main() -> None:
    rew, rep = mod.evaluate(GT, perfect_pred())
    assert rew == 1, f"Exact GT should pass: {rep}"

    # Single misclassified smear must fail
    p = perfect_pred()
    p["cell_class_by_smear"]["smear_01"] = "promyelocyte"
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Single misclassification must fail"

    # Missing immature alert ID must fail
    p = perfect_pred()
    p["immature_myeloid_alert_ids"].pop()
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Incomplete immature alert list must fail"

    # Unsorted alert list must fail
    p = perfect_pred()
    p["immature_myeloid_alert_ids"] = list(reversed(p["immature_myeloid_alert_ids"]))
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Unsorted alert list must fail"

    # Extra top-level key must fail
    p = perfect_pred()
    p["extra"] = 1
    rew, _ = mod.evaluate(GT, p)
    assert rew == 0, "Extra top-level key must fail"

    # Duplicate or whitespace-colliding JSON keys must be rejected
    for bad_json in ['{"a": 1, "a": 2}', '{"a": 1, " a ": 2}']:
        try:
            mod.load_json_strict(bad_json)
            raise AssertionError(f"Expected ValueError for {bad_json}")
        except ValueError:
            pass

    print("All 6 unit tests PASSED for med-bonemarrow-cytology-001!")


if __name__ == "__main__":
    main()

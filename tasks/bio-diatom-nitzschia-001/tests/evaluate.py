#!/usr/bin/env python3
"""Strict binary verifier for bio-diatom-nitzschia-001."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path
from typing import Any


def load_json_no_duplicates(path: Path) -> tuple[Any | None, str | None]:
    if not path.exists():
        return None, f"prediction file not found: {path}"
    try:
        raw = path.read_text(encoding="utf-8")
    except Exception as exc:
        return None, f"failed to read prediction file: {exc}"
    if not raw.strip():
        return None, "prediction file is empty"

    def reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        obj: dict[str, Any] = {}
        seen_normalized: set[str] = set()
        for k, v in pairs:
            if not isinstance(k, str):
                raise ValueError(f"non-string key encountered: {k!r}")
            norm = k.strip()
            if k in obj or norm in seen_normalized:
                raise ValueError(f"duplicate or whitespace-colliding JSON key: {k!r}")
            seen_normalized.add(norm)
            obj[k] = v
        return obj

    try:
        data = json.loads(raw, object_pairs_hook=reject_duplicate_keys)
    except Exception as exc:
        return None, f"invalid JSON: {exc}"
    return data, None


def evaluate(gt: dict[str, Any], pred: Any) -> dict[str, Any]:
    gt_map: dict[str, str] = gt["species_by_specimen"]
    allowed_species: set[str] = set(gt["allowed_species"])
    expected_specimens = set(gt_map.keys())
    expected_root_keys = {"species_by_specimen"}

    report: dict[str, Any] = {
        "reward": 0,
        "exact_match": False,
        "total_specimens": len(gt_map),
        "correct_specimens": 0,
        "accuracy": 0.0,
        "errors": [],
        "mismatches": [],
        "per_species_accuracy": {},
    }

    if not isinstance(pred, dict):
        report["errors"].append("root JSON value must be an object")
        return report

    root_keys = set(pred.keys())
    if root_keys != expected_root_keys:
        missing = sorted(expected_root_keys - root_keys)
        extra = sorted(root_keys - expected_root_keys)
        report["errors"].append(
            f"root key mismatch: missing={missing}, unexpected_extra={extra}"
        )
        return report

    pred_map = pred["species_by_specimen"]
    if not isinstance(pred_map, dict):
        report["errors"].append("species_by_specimen must be a JSON object")
        return report

    pred_keys = set(pred_map.keys())
    if pred_keys != expected_specimens:
        missing = sorted(expected_specimens - pred_keys)
        extra = sorted(pred_keys - expected_specimens)
        report["errors"].append(
            f"specimen key mismatch: missing={missing}, unexpected_extra={extra}"
        )
        return report

    type_or_label_errors: list[str] = []
    correct = 0
    species_totals: Counter[str] = Counter()
    species_correct: Counter[str] = Counter()
    mismatches: list[dict[str, str]] = []

    for sid in sorted(expected_specimens):
        true_sp = gt_map[sid]
        species_totals[true_sp] += 1
        val = pred_map[sid]
        if not isinstance(val, str):
            type_or_label_errors.append(f"{sid}: expected string, got {type(val).__name__}")
            mismatches.append({"specimen": sid, "expected": true_sp, "predicted": repr(val)})
            continue
        if val not in allowed_species:
            type_or_label_errors.append(f"{sid}: invalid species label {val!r}")
            mismatches.append({"specimen": sid, "expected": true_sp, "predicted": val})
            continue
        if val == true_sp:
            correct += 1
            species_correct[true_sp] += 1
        else:
            mismatches.append({"specimen": sid, "expected": true_sp, "predicted": val})

    report["correct_specimens"] = correct
    report["accuracy"] = round(correct / len(gt_map), 6)
    report["mismatches"] = mismatches
    report["per_species_accuracy"] = {
        sp: {
            "correct": species_correct[sp],
            "total": species_totals[sp],
            "accuracy": round(species_correct[sp] / species_totals[sp], 4),
        }
        for sp in sorted(species_totals)
    }
    if type_or_label_errors:
        report["errors"].extend(type_or_label_errors)

    exact = (correct == len(gt_map)) and not report["errors"]
    report["exact_match"] = exact
    report["reward"] = 1 if exact else 0
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description="Evaluate bio-diatom-nitzschia-001 predictions.")
    parser.add_argument("--gt", required=True, type=Path)
    parser.add_argument("--pred", required=True, type=Path)
    parser.add_argument("--reward", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()

    gt = json.loads(args.gt.read_text(encoding="utf-8"))
    pred, parse_err = load_json_no_duplicates(args.pred)

    if parse_err is not None:
        report = {
            "reward": 0,
            "exact_match": False,
            "total_specimens": len(gt["species_by_specimen"]),
            "correct_specimens": 0,
            "accuracy": 0.0,
            "errors": [parse_err],
            "mismatches": [],
            "per_species_accuracy": {},
        }
    else:
        report = evaluate(gt, pred)

    args.reward.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.reward.write_text(f"{report['reward']}\n", encoding="utf-8")
    args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"bio-diatom-nitzschia-001: reward={report['reward']} "
        f"({report['correct_specimens']}/{report['total_specimens']}, "
        f"acc={report['accuracy']:.4f}, errors={len(report['errors'])})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

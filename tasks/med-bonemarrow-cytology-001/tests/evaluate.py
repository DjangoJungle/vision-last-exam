#!/usr/bin/env python3
"""Offline deterministic binary verifier for med-bonemarrow-cytology-001."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

REQUIRED_TOP_KEYS = {"cell_class_by_smear", "immature_myeloid_alert_ids"}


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
    return json.loads(text, object_pairs_hook=_strict_object_pairs_hook)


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

    if set(pred.keys()) != REQUIRED_TOP_KEYS:
        report["errors"].append(f"top-level keys must be exactly {sorted(REQUIRED_TOP_KEYS)}, got {sorted(pred.keys())}")
        return 0, report

    valid_classes = set(gt["classes"])
    gt_cls: dict[str, str] = gt["cell_class_by_smear"]
    valid_smears = set(gt_cls.keys())

    pred_cls = pred.get("cell_class_by_smear")
    correct = 0
    per_class_correct: dict[str, int] = {c: 0 for c in sorted(valid_classes)}
    per_class_total: dict[str, int] = {c: 0 for c in sorted(valid_classes)}
    mismatches: list[str] = []

    if not isinstance(pred_cls, dict):
        report["errors"].append("cell_class_by_smear must be a JSON object")
    elif set(pred_cls.keys()) != valid_smears:
        report["errors"].append(f"cell_class_by_smear keys must be exactly smear_01..smear_{len(valid_smears):02d}")
    else:
        for sid in sorted(valid_smears):
            gv = gt_cls[sid]
            pv = pred_cls[sid]
            per_class_total[gv] += 1
            if not isinstance(pv, str) or pv not in valid_classes:
                report["errors"].append(f"Invalid class for {sid}: {pv!r}")
                mismatches.append(f"{sid}(got={pv!r}, gt={gv})")
            elif pv == gv:
                correct += 1
                per_class_correct[gv] += 1
            else:
                mismatches.append(f"{sid}(got={pv}, gt={gv})")

    cls_exact = (correct == len(valid_smears)) and len(report["errors"]) == 0
    if not cls_exact and not any("cell_class_by_smear" in e for e in report["errors"]):
        report["errors"].append(f"cell_class_by_smear accuracy={correct}/{len(valid_smears)} < 18/18: {mismatches}")

    pred_alert = pred.get("immature_myeloid_alert_ids")
    gt_alert: list[str] = gt["immature_myeloid_alert_ids"]
    alert_exact = False
    if not isinstance(pred_alert, list) or not all(isinstance(x, str) for x in pred_alert):
        report["errors"].append("immature_myeloid_alert_ids must be a list of smear ID strings")
    elif len(set(pred_alert)) != len(pred_alert):
        report["errors"].append("immature_myeloid_alert_ids contains duplicate IDs")
    elif not set(pred_alert).issubset(valid_smears):
        report["errors"].append(f"immature_myeloid_alert_ids contains invalid smear IDs: {sorted(set(pred_alert) - valid_smears)}")
    else:
        alert_exact = (pred_alert == gt_alert)
        if not alert_exact:
            report["errors"].append(f"immature_myeloid_alert_ids mismatch: got {pred_alert}, expected {gt_alert}")

    report["checks"] = {
        "accuracy": f"{correct}/{len(valid_smears)}",
        "accuracy_float": round(correct / len(valid_smears), 4),
        "cell_class_exact": cls_exact,
        "per_class_accuracy": {c: f"{per_class_correct[c]}/{per_class_total[c]}" for c in sorted(valid_classes)},
        "immature_alert_exact": alert_exact,
    }

    passed = len(report["errors"]) == 0 and cls_exact and alert_exact
    report["passed"] = passed
    return (1 if passed else 0), report


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gt", required=True)
    parser.add_argument("--pred", required=True)
    parser.add_argument("--reward", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    gt = json.loads(Path(args.gt).read_text(encoding="utf-8"))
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

#!/usr/bin/env python3
import argparse
import json
from pathlib import Path

VALID_LABELS = {
    "aggressive_threat",
    "affiliative_lipsmack",
    "submissive_grimace",
    "neutral_non_social",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--pred", required=True)
    ap.add_argument("--reward", required=True)
    ap.add_argument("--report", required=True)
    args = ap.parse_args()

    gt_data = json.loads(Path(args.gt).read_text(encoding="utf-8"))
    gt_map = gt_data["predictions"]
    keys = sorted(gt_map.keys())

    pred_path = Path(args.pred)
    if not pred_path.exists():
        report = {"status": "missing_answer", "reward": 0.0, "correct": 0, "total": len(keys)}
        Path(args.reward).write_text("0\n", encoding="utf-8")
        Path(args.report).write_text(json.dumps(report, indent=2), encoding="utf-8")
        return

    try:
        raw = json.loads(pred_path.read_text(encoding="utf-8"))
        if isinstance(raw, dict):
            pred_map = raw.get("predictions", raw)
            if not isinstance(pred_map, dict):
                pred_map = {}
        else:
            pred_map = {}
    except Exception as exc:
        report = {"status": "invalid_json", "error": str(exc), "reward": 0.0}
        Path(args.reward).write_text("0\n", encoding="utf-8")
        Path(args.report).write_text(json.dumps(report, indent=2), encoding="utf-8")
        return

    correct = 0
    per_clip = {}
    class_tot = {c: 0 for c in sorted(VALID_LABELS)}
    class_ok = {c: 0 for c in sorted(VALID_LABELS)}
    invalid_labels = []

    for k in keys:
        gt_lbl = gt_map[k]
        p_lbl = pred_map.get(k)
        if isinstance(p_lbl, str):
            p_lbl = p_lbl.strip()
        if not isinstance(p_lbl, str) or p_lbl not in VALID_LABELS:
            invalid_labels.append({k: p_lbl})
        ok = (p_lbl == gt_lbl)
        class_tot[gt_lbl] += 1
        if ok:
            correct += 1
            class_ok[gt_lbl] += 1
        per_clip[k] = {"gt": gt_lbl, "pred": p_lbl, "correct": ok}

    acc = correct / len(keys) if keys else 0.0
    per_class_recall = {c: round(class_ok[c] / class_tot[c], 4) for c in class_tot if class_tot[c] > 0}
    min_class_ok = min(class_ok.values()) if class_ok else 0

    # Strict binary pass: exact 12/12 match
    passed = (correct == len(keys))
    reward = 1 if passed else 0

    report = {
        "status": "ok",
        "reward": float(reward),
        "passed": passed,
        "correct": correct,
        "total": len(keys),
        "accuracy": round(acc, 4),
        "per_class_recall": per_class_recall,
        "invalid_labels": invalid_labels,
        "per_clip": per_clip,
    }
    Path(args.reward).write_text(f"{reward}\n", encoding="utf-8")
    Path(args.report).write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()

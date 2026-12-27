#!/usr/bin/env python3
"""Unit tests for bio-diatom-nitzschia-001 verifier edge cases (TASK_DESIGN §4.3)."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

TASK_DIR = Path(__file__).resolve().parents[2]
EVAL_PY = TASK_DIR / "tests" / "evaluate.py"
GT_PATH = TASK_DIR / "tests" / "gt.json"


def run_eval(pred_content: str | None) -> tuple[int, int, dict]:
    with tempfile.TemporaryDirectory() as tmp:
        tmp_p = Path(tmp)
        pred_p = tmp_p / "answer.json"
        if pred_content is not None:
            pred_p.write_text(pred_content, encoding="utf-8")
        rew_p = tmp_p / "reward.txt"
        rep_p = tmp_p / "report.json"
        proc = subprocess.run(
            [sys.executable, str(EVAL_PY), "--gt", str(GT_PATH), "--pred", str(pred_p),
             "--reward", str(rew_p), "--report", str(rep_p)],
            capture_output=True, text=True, check=False,
        )
        assert proc.returncode == 0, f"evaluate.py crashed: {proc.stderr}"
        reward = int(rew_p.read_text(encoding="utf-8").strip())
        report = json.loads(rep_p.read_text(encoding="utf-8"))
        return proc.returncode, reward, report


def main() -> None:
    gt = json.loads(GT_PATH.read_text(encoding="utf-8"))
    gt_map = gt["species_by_specimen"]

    # 1. Exact oracle passes
    _, rew, rep = run_eval(json.dumps({"species_by_specimen": gt_map}))
    assert rew == 1 and rep["correct_specimens"] == 24 and rep["exact_match"] is True

    # 2. Single wrong species fails strictly
    bad = dict(gt_map)
    bad["specimen_05"] = "nitzschia_paleacea"
    _, rew, rep = run_eval(json.dumps({"species_by_specimen": bad}))
    assert rew == 0 and rep["correct_specimens"] == 23

    # 3. Missing specimen key fails
    missing = dict(gt_map)
    del missing["specimen_24"]
    _, rew, rep = run_eval(json.dumps({"species_by_specimen": missing}))
    assert rew == 0 and rep["errors"]

    # 4. Unexpected extra specimen key fails (§4.3)
    extra_sp = dict(gt_map)
    extra_sp["specimen_25"] = "nitzschia_palea"
    _, rew, rep = run_eval(json.dumps({"species_by_specimen": extra_sp}))
    assert rew == 0 and rep["errors"]

    # 5. Unexpected extra top-level key fails (§4.3)
    _, rew, rep = run_eval(json.dumps({"species_by_specimen": gt_map, "extra_field": True}))
    assert rew == 0 and rep["errors"]

    # 6. Duplicate JSON keys rejected (§4.3)
    dup_raw = '{"species_by_specimen": ' + json.dumps(gt_map) + ', "species_by_specimen": ' + json.dumps(gt_map) + '}'
    _, rew, rep = run_eval(dup_raw)
    assert rew == 0 and rep["errors"]

    # 7. Null or non-string prediction value rejected crash-free
    null_val = dict(gt_map)
    null_val["specimen_01"] = None
    _, rew, rep = run_eval(json.dumps({"species_by_specimen": null_val}))
    assert rew == 0 and rep["errors"]

    # 8. Invalid species string rejected
    inv = dict(gt_map)
    inv["specimen_01"] = "navicula_veneta"
    _, rew, rep = run_eval(json.dumps({"species_by_specimen": inv}))
    assert rew == 0 and rep["errors"]

    # 9. Empty / malformed JSON rejected crash-free
    _, rew, _ = run_eval("")
    assert rew == 0
    _, rew, _ = run_eval("{not valid json")
    assert rew == 0

    # 10. Missing answer file rejected crash-free
    _, rew, _ = run_eval(None)
    assert rew == 0

    print("ALL 10/10 bio-diatom-nitzschia-001 evaluator unit tests PASSED!")


if __name__ == "__main__":
    main()

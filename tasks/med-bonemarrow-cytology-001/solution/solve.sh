#!/usr/bin/env bash
set -euo pipefail

workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"

cat <<'EOF' > "$workspace/answer.json"
{
  "cell_class_by_smear": {
    "smear_01": "myeloblast",
    "smear_02": "metamyelocyte",
    "smear_03": "monocyte",
    "smear_04": "metamyelocyte",
    "smear_05": "metamyelocyte",
    "smear_06": "eosinophil",
    "smear_07": "myelocyte",
    "smear_08": "plasma_cell",
    "smear_09": "erythroblast",
    "smear_10": "erythroblast",
    "smear_11": "myelocyte",
    "smear_12": "promyelocyte",
    "smear_13": "eosinophil",
    "smear_14": "plasma_cell",
    "smear_15": "myeloblast",
    "smear_16": "monocyte",
    "smear_17": "promyelocyte",
    "smear_18": "promyelocyte"
  },
  "immature_myeloid_alert_ids": [
    "smear_01",
    "smear_12",
    "smear_15",
    "smear_17",
    "smear_18"
  ]
}
EOF

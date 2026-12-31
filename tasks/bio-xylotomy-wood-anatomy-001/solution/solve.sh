#!/usr/bin/env bash
set -euo pipefail

workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"

cat <<'EOF' > "$workspace/answer.json"
{
  "predictions": {
    "specimen_01": "AFZELIA_BIPINDENSIS",
    "specimen_02": "ALBIZIA_FERRUGINEA",
    "specimen_03": "GILBERTIODENDRON_DEWEVREI",
    "specimen_04": "AFZELIA_BIPINDENSIS",
    "specimen_05": "AFZELIA_AFRICANA",
    "specimen_06": "INTSIA_BIJUGA",
    "specimen_07": "JULBERNARDIA_SERETII",
    "specimen_08": "BERLINIA_GRANDIFLORA",
    "specimen_09": "JULBERNARDIA_SERETII",
    "specimen_10": "AFZELIA_PACHYLOBA",
    "specimen_11": "AFZELIA_BIPINDENSIS",
    "specimen_12": "BERLINIA_GRANDIFLORA",
    "specimen_13": "INTSIA_BIJUGA",
    "specimen_14": "AFZELIA_AFRICANA"
  }
}
EOF

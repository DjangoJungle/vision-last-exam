#!/usr/bin/env bash
set -euo pipefail

workspace="${VLE_WORKSPACE_DIR:-/workspace}"
mkdir -p "$workspace"

cat <<'EOF' > "$workspace/answer.json"
{
  "species_by_specimen": {
    "specimen_01": "nitzschia_sociabilis",
    "specimen_02": "nitzschia_capitellata",
    "specimen_03": "nitzschia_sociabilis",
    "specimen_04": "nitzschia_soratensis",
    "specimen_05": "nitzschia_palea",
    "specimen_06": "nitzschia_fonticola",
    "specimen_07": "nitzschia_dissipata",
    "specimen_08": "nitzschia_palea",
    "specimen_09": "nitzschia_filiformis",
    "specimen_10": "nitzschia_paleacea",
    "specimen_11": "nitzschia_soratensis",
    "specimen_12": "nitzschia_dissipata",
    "specimen_13": "nitzschia_fonticola",
    "specimen_14": "nitzschia_capitellata",
    "specimen_15": "nitzschia_supralitorea",
    "specimen_16": "nitzschia_dissipata",
    "specimen_17": "nitzschia_amphibia",
    "specimen_18": "nitzschia_paleacea",
    "specimen_19": "nitzschia_supralitorea",
    "specimen_20": "nitzschia_palea",
    "specimen_21": "nitzschia_fonticola",
    "specimen_22": "nitzschia_paleacea",
    "specimen_23": "nitzschia_palea",
    "specimen_24": "nitzschia_amphibia"
  }
}
EOF

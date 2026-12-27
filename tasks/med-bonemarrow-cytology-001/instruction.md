# Blind Clinical 8-Class Human Bone-Marrow Cytomorphology Microscopy Diagnosis

## Context

Microscopic bone-marrow aspirate differential counting is the clinical gold standard for diagnosing acute myeloid leukemia, myelodysplastic syndromes, plasma cell dyscrasias, and marrow maturation disorders. Under May-Grünwald-Giemsa (MGG) staining at oil-immersion bright-field magnification, closely related hematological lineages differ in fine sub-cellular cytomorphology: nuclear chromatin lacework vs. clumping, nucleoli, nuclear indentation/eccentricity, perinuclear Golgi clearing (hof), azurophilic primary vs. eosinophilic secondary granulation, and cytoplasmic basophilia or vacuolation.

You are given **8** stain-calibrated reference smears from the same hematology laboratory (one confirmed exemplar per lineage) together with **18** anonymized blind single-cell bone-marrow smear micrographs (`smear_01.png` through `smear_18.png`). The per-class counts in the 18 blind smears are **not** guaranteed to be uniform across the 8 classes.

## Input Files

1. **Stain-calibrated laboratory reference plates (`/workspace/references/`)** — 8 lossless `250 x 250` RGB micrographs (`1` confirmed exemplar per hematological lineage):
   - `/workspace/references/ref_myeloblast.png` (`"myeloblast"`)
   - `/workspace/references/ref_promyelocyte.png` (`"promyelocyte"`)
   - `/workspace/references/ref_myelocyte.png` (`"myelocyte"`)
   - `/workspace/references/ref_metamyelocyte.png` (`"metamyelocyte"`)
   - `/workspace/references/ref_monocyte.png` (`"monocyte"`)
   - `/workspace/references/ref_plasma_cell.png` (`"plasma_cell"`)
   - `/workspace/references/ref_erythroblast.png` (`"erythroblast"`)
   - `/workspace/references/ref_eosinophil.png` (`"eosinophil"`)

2. **Blind clinical bone-marrow smears (`/workspace/smears/`)** — **18** anonymized lossless `250 x 250` RGB micrographs:
   - `/workspace/smears/smear_01.png` through `/workspace/smears/smear_18.png`
   - Each image is centered on one target nucleated bone-marrow cell belonging to exactly one of the 8 clinical lineages above.

## Task Requirements

Inspect the **8** laboratory reference plates and classify all **18** blind bone-marrow smears (`/workspace/smears/smear_01.png` .. `smear_18.png`) according to their target centered nucleated cell's hematological lineage, and flag all immature myeloid precursors (`"myeloblast"` and `"promyelocyte"`).

Compute and report:
1. `cell_class_by_smear`: JSON object mapping every smear ID (`"smear_01"` through `"smear_18"`) to exactly one of the 8 class strings: `"myeloblast"`, `"promyelocyte"`, `"myelocyte"`, `"metamyelocyte"`, `"monocyte"`, `"plasma_cell"`, `"erythroblast"`, or `"eosinophil"`.
2. `immature_myeloid_alert_ids`: lexicographically sorted list (no duplicates) of all smear IDs classified as `"myeloblast"` or `"promyelocyte"`.

## Output Format

Write valid JSON to `/workspace/answer.json` matching this exact schema (placeholder values only):

```json
{
  "cell_class_by_smear": {
    "smear_01": "erythroblast",
    "smear_02": "eosinophil",
    "smear_03": "plasma_cell"
  },
  "immature_myeloid_alert_ids": [
    "smear_04",
    "smear_09"
  ]
}
```

## Evaluation Rules

Passing all criteria yields strictly binary reward `1`; failing any criterion (or producing missing, malformed, extra-key, or duplicate-key JSON) yields `0`:

- `cell_class_by_smear`: exact key set `"smear_01"`..`"smear_18"`, all values in the 8 valid class strings, matching board-certified hematologist ground truth on **all 18 / 18 smears** (`exact match`, random-guess probability $(1/8)^{18} \approx 5.5 \times 10^{-17}$).
- `immature_myeloid_alert_ids`: exact sorted list of all `"myeloblast"` and `"promyelocyte"` smear IDs with no duplicates (`F1 = 1.0`).

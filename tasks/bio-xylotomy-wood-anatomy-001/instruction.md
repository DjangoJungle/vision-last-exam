# Forensic Tropical Hardwood Xylotomy (Transverse Wood Anatomy) Identification

## Task Overview
You are given native lossless `1024 × 1024` 8-bit grayscale transverse cross-section (end-grain) macro-photographs from **22 physically distinct** vouchered tropical legume (*Fabaceae*) hardwood specimens imaged on the same optical scanner at identical physical pixel scale. All 8 target species belong to a visually similar lozenge-/winged-aliform paratracheal parenchyma guild spanning closely related *Detarioideae* and *Mimosoideae* timber species (including IUCN Vulnerable / CITES-protected *Afzelia* hardwoods and their commercial look-alikes).

## Workspace Files
- `/workspace/references/`: **8 labeled reference specimens** (1 vouchered tree per species, 8 PNG files total):
  - `AFZELIA_AFRICANA.png`
  - `AFZELIA_BIPINDENSIS.png`
  - `AFZELIA_PACHYLOBA.png`
  - `ALBIZIA_FERRUGINEA.png`
  - `BERLINIA_GRANDIFLORA.png`
  - `GILBERTIODENDRON_DEWEVREI.png`
  - `INTSIA_BIJUGA.png`
  - `JULBERNARDIA_SERETII.png`
- `/workspace/queries/`: **14 unlabeled blind test specimens** (`specimen_01.png` through `specimen_14.png`, 14 PNG files total).

All 22 specimens come from strictly disjoint physical museum vouchers (zero tree/voucher overlap between `/workspace/references/` and `/workspace/queries/`).

**Important notes:**
- Transverse end-grain sections have **no canonical compass orientation**: wood rays and growth-ring boundaries may appear vertical, horizontal, or oblique depending on how each wood block was positioned on the scanner.
- **Species counts in `/workspace/queries/` are not constrained to be equal**; classify each blind specimen independently based on its diagnostic transverse IAWA wood-anatomy features (paratracheal parenchyma sheath morphology and thickness, marginal parenchyma band continuity and spacing, vessel diameter/density/multiples/luminal deposits, ray spacing/width/deflection, and fiber ground tissue).

## Target Classes (8 Exact Species Labels)
The 8 exact allowed uppercase class strings are:
`AFZELIA_AFRICANA`, `AFZELIA_BIPINDENSIS`, `AFZELIA_PACHYLOBA`, `ALBIZIA_FERRUGINEA`, `BERLINIA_GRANDIFLORA`, `GILBERTIODENDRON_DEWEVREI`, `INTSIA_BIJUGA`, `JULBERNARDIA_SERETII`.

## Output Requirements
Write a single standard UTF-8 JSON file (without BOM, regular file, not a symlink, $\le 65{,}536$ bytes, no duplicate or whitespace-colliding keys, no `NaN`/`Infinity` constants) to `/workspace/answer.json` containing **exactly one top-level key `"predictions"`**, whose value is a JSON object mapping every exact key `"specimen_01"` through `"specimen_14"` (all 14 keys required, no extra or missing keys) to one of the 8 exact species strings above:

```json
{
  "predictions": {
    "specimen_01": "<species_label>",
    "specimen_02": "<species_label>",
    "specimen_03": "<species_label>",
    "specimen_04": "<species_label>",
    "specimen_05": "<species_label>",
    "specimen_06": "<species_label>",
    "specimen_07": "<species_label>",
    "specimen_08": "<species_label>",
    "specimen_09": "<species_label>",
    "specimen_10": "<species_label>",
    "specimen_11": "<species_label>",
    "specimen_12": "<species_label>",
    "specimen_13": "<species_label>",
    "specimen_14": "<species_label>"
  }
}
```

## Evaluation
Scoring is deterministic binary pass/fail (`{0, 1}`): `reward = 1` if and only if `/workspace/answer.json` conforms strictly to the schema above and all **14 / 14** blind specimens match their exact ground-truth species label; otherwise `reward = 0`.

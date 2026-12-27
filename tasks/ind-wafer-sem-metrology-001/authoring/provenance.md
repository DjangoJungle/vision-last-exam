# Provenance & Verification Notes — `ind-wafer-sem-metrology-001` (v6)

## Source Dataset
- **Title**: Carinthia-S: Semiconductor Wafer SEM Defect Segmentation Dataset
- **Repository / DOI**: Zenodo `16895427` (`https://doi.org/10.5281/zenodo.16895427`, published 2025)
- **License**: `CC-BY-4.0`
- **Privacy / Face Policy**: `strict_zero_face` (100% inorganic silicon semiconductor SEM micrographs)

## Asset Curation & 3D Everhart-Thomley Topographic Relief Stratification
108 real `512x512` blind inspection SEM micrographs plus 4 same-instrument topographic reference micrographs (`ref_particle.png`, `ref_pit.png`, `ref_scratch.png`, `ref_burn.png`) were center-cropped to `456x456` (removing SEM acquisition frame borders without rescaling or synthetic edits), stripped of metadata, and deterministically shuffled (`die_001.png` .. `die_108.png`):
- **18 Clean dies** (`label=6`, `area = 0 px`, including real electron-beam charging boxes).
- **8 Through-crack dies** (`label=2`): edge-to-edge cleavage cracks with ground-truth axial orientations from principal eigenvectors of expert masks (`<= 2.0°` mod 180).
- **18 Surface-scratch dies** (`label=1`, including fine discontinuous skip-scratches): axial orientations (`<= 3.0°` mod 180).
- **3 Charred thermal burn dies** (`label=5`): localized thermal/burn anomalies with per-die centroid localization (`<= 5.0 px`).
- **16 Micro-defect dies** (`label=3`, sub-micron anomalies confounded by real SEM electron-beam charging boxes with zero prompt hint): per-die centroid localization (`<= 5.0 px`).
- **16 Moderate convex surface particles** (`label=3`) and **14 Moderate concave substrate pits** (`label=4`), matched across area, substrate brightness, and mean intensity so only Everhart-Thomley secondary-electron topographic shading polarity separates convex particles from concave pits.
- **15 Critical-reject dies** (`label=3/4`): 15/15 exact 3D relief classification, 15/15 per-die centroids (`<= 8.0 px`), exact `top3_critical_die_ids_descending` ranking, and cast-shadow-free 3D body pixel metrology (`largest_defect_area_px` & `critical_group_mean_area_px <= 4.0%`, `largest_defect_centroid_xy <= 4.5 px`).

## Verification Summary
- Harbor Docker `Oracle = 1.000` (`41s`), `Nop = 0.000` (`8s`).
- `uv run python3 scripts/validate_tasks.py --pr-base origin/main`: PASSED (0 warnings).
- Strictly isolated blind evaluation (`Gemini-4-Neon`): `Reward = 0.000` (failed skip-scratch classification on `die_085` and cast-shadow-free critical area tolerances at `4.12%` and `7.15%`).

# Provenance & Verification Notes — `ind-wafer-sem-metrology-001`

## Source Dataset
- **Title**: Carinthia-S: Semiconductor Wafer SEM Defect Segmentation Dataset
- **Repository / DOI**: Zenodo `16895427` (`https://doi.org/10.5281/zenodo.16895427`, published 2025)
- **License**: `CC-BY-4.0`
- **Privacy / Face Policy**: `strict_zero_face` (100% inorganic silicon semiconductor SEM micrographs)

## Asset Curation & 3D Everhart-Thomley Topographic Relief Stratification
60 real `512x512` blind inspection SEM micrographs plus 2 same-instrument topographic reference micrographs (`ref_particle.png`, `ref_pit.png`) were center-cropped to `456x456` (removing SEM acquisition frame borders without rescaling or synthetic edits), stripped of metadata, and deterministically shuffled (`die_001.png` .. `die_060.png`):
- **10 Clean dies** (`label=6`, `area = 0 px`).
- **8 Linear through-crack dies** (all 8 `label=2` cleavage cracks in Carinthia-S): edge-to-edge straight dark cracks with ground-truth axial orientations from principal eigenvectors of expert masks (`20.24°` .. `158.42°`).
- **8 Micro-defect dies** (`label=3`, expert area `273–556 px`, 5 of 8 containing real central SEM electron-beam charging marks with zero prompt hint).
- **12 Moderate convex surface particles** (`label=3`, area `5039 ± 1668 px`, substrate `bg = 97.15`, mean contrast `-25.39`) and **10 Moderate concave substrate pits** (`label=4`, area `4824 ± 1782 px`, substrate `bg = 98.36`, mean contrast `-28.44`), matched across area, substrate brightness, and mean intensity so only Everhart-Thomley secondary-electron topographic shading polarity (`dip_x ∈ [-3.67, -1.45]` vs `[+4.06, +7.59]`) separates them.
- **12 Critical-reject dies** (`label=3/4`, expert area `35,865–54,608 px`, cross-algorithm IoU `>= 0.90`, #1 `54,608 px` leading #2 by `+27%`).

## Anti-Shortcut & Superhuman-Vision Verification
- Zero prompt hints about SEM charging artifacts, crack pixel width, or detector azimuth direction.
- Exact 6-way partition gate (`F1 == 1.0` on all 6 categories, 60/60 dies exact) plus `<= 2.0°` crack orientations and `<= 5.0%` / `<= 4.5 px` critical metrology.

# Provenance: `med-bonemarrow-cytology-001`

## Source Dataset
- **Dataset**: Munich University Hospital Bone Marrow Cytomorphology Dataset (*Blood* 2021, Matek et al.)
- **Source Identifier**: `tcia:10.7937/TCIA.AXH3-T579` (HuggingFace mirror: `ekim15/bone_marrow_cell_dataset`)
- **License**: `CC-BY-4.0`
- **Human Subject Policy**: `strict_zero_face` (single-cell oil-immersion May-Grünwald-Giemsa bone-marrow microscopy micrographs only; zero patient identifiers or faces).

## Asset Construction & Quality Audit
- Selected 26 visually audited, sharp, un-smudged `250 x 250` RGB micrographs from the held-out clinical test split (`8` stain-calibrated laboratory reference plates, 1 per class + `18` blind shuffled smears with non-uniform per-class counts `[2, 3, 2, 3, 2, 2, 2, 2]` to prevent pigeonhole-elimination shortcuts).
- Stripped all PNG/EXIF metadata chunks (`2.29 MiB` total).
- Ground-truth class labels originate directly from board-certified clinical hematologist expert microscopy annotations (`BLA`, `PMO`, `MYB`, `MMZ`, `MON`, `PLM`, `EBO`, `EOS`).

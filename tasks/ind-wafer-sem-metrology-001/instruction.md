# Semiconductor Wafer Lot 7-Class SEM Morphology, Scratch/Crack Discrimination & 3D Relief Audit

You are auditing an inspection lot of **88** real Scanning Electron Microscope (SEM) micrographs captured on a single production SEM instrument from an unstructured silicon wafer layer. All grayscale PNG images (`456 x 456` pixels each) are located at:

- **Blind inspection lot (88 dies)**: `/workspace/dies/die_001.png` through `/workspace/dies/die_088.png`
- **Same-instrument physical references (3 dies)**:
  - `/workspace/references/ref_particle.png` — exemplar **convex surface particle** resting above the silicon wafer surface;
  - `/workspace/references/ref_pit.png` — exemplar **concave substrate pit / void** recessed into the silicon wafer surface;
  - `/workspace/references/ref_scratch.png` — exemplar **linear surface abrasion scratch / polishing trench**.

Every die in the 88-die lot belongs to **exactly one** of seven mutually exclusive physical categories:
1. **Clean die (`clean_die_ids`)**: uniform silicon substrate with zero physical defects (ignoring normal SEM acquisition artifacts).
2. **Through-crack die (`through_crack_die_ids`)**: traversed edge-to-edge by a razor-thin straight dark cleavage crack spanning across the full field of view.
3. **Surface scratch die (`surface_scratch_die_ids`)**: contains a linear surface polishing scratch / abrasion trench of the same physical morphology class as `/workspace/references/ref_scratch.png` (note: scratches may span partial or full field of view and may have footprint areas either below or above `10000` pixels; all linear surface scratches belong exclusively to `surface_scratch_die_ids`, never to `through_crack_die_ids`, `moderate_*`, or `critical_reject_ids`).
4. **Micro-defect die (`micro_defect_die_ids`)**: non-crack, non-scratch compact defective die whose true physical defect footprint area is strictly less than **`1000` pixels** (`0 < area < 1000`).
5. **Moderate convex particle die (`moderate_particle_die_ids`)**: non-crack, non-scratch compact defective die with moderate defect footprint area (`1000 <= area <= 10000` pixels) whose defect is a **convex surface particle** matching the topographic relief polarity of `/workspace/references/ref_particle.png`.
6. **Moderate concave pit die (`moderate_pit_die_ids`)**: non-crack, non-scratch compact defective die with moderate defect footprint area (`1000 <= area <= 10000` pixels) whose defect is a **concave substrate pit / void** matching the topographic relief polarity of `/workspace/references/ref_pit.png`.
7. **Critical-reject die (`critical_reject_ids`)**: non-crack, non-scratch compact defective die whose true physical defect footprint area strictly exceeds **`10000` pixels** (this group contains both large convex particles and large concave pits).

## Inspection Specification

Perform automated quantitative multi-morphology, localization, and 3D topographic-relief inspection across all 88 micrographs (`die_001` through `die_088`) and compute:

1. **Exact 7-way lot partition**:
   - `clean_die_ids`
   - `through_crack_die_ids`
   - `surface_scratch_die_ids`
   - `micro_defect_die_ids`
   - `moderate_particle_die_ids`
   - `moderate_pit_die_ids`
   - `critical_reject_ids`
2. **Linear defect axial orientations**:
   - `through_crack_orientations_deg`: JSON object mapping every die ID in `through_crack_die_ids` to its crack axis orientation in degrees in `[0, 180)`, measured clockwise from the positive `+x` (horizontal rightward) axis in standard image coordinates (`+x` rightward, `+y` downward; i.e., `atan2(dy, dx) mod 180`, so horizontal is `0°` and vertical is `90°`).
   - `surface_scratch_orientations_deg`: JSON object mapping every die ID in `surface_scratch_die_ids` to its scratch principal axis orientation in degrees in `[0, 180)` under the same image coordinate convention.
3. **Micro-defect precision localization**:
   - `micro_defect_centroids_xy`: JSON object mapping every die ID in `micro_defect_die_ids` to the `[x, y]` pixel center-of-mass coordinates of its true physical micro-defect mask (origin `(0, 0)` at top-left pixel center, `x` rightward `[0, 455]`, `y` downward `[0, 455]`).
4. **Critical-reject 3D relief & worst-die metrology**:
   - `critical_reject_relief`: JSON object mapping every die ID in `critical_reject_ids` to either `"particle"` (convex) or `"pit"` (concave).
   - `largest_defect_die_id`: the single die in `critical_reject_ids` with the largest compact defect footprint area in pixels.
   - `largest_defect_area_px`: its defect footprint area in pixels.
   - `largest_defect_centroid_xy`: the `[x, y]` center-of-mass coordinates of its defect mask in image pixel coordinates.
   - `critical_group_mean_area_px`: arithmetic mean defect footprint area (in pixels) across all dies in `critical_reject_ids`.
5. **Lot-level count**:
   - `total_defective_dies`: integer count of all defective dies (`88 - len(clean_die_ids)`).

## Required Output Format

Write a single valid JSON object to `/workspace/answer.json` with **exact** keys and types (illustrative schema example with placeholder values only):

```json
{
  "clean_die_ids": ["die_001", "die_010"],
  "through_crack_die_ids": ["die_005", "die_018"],
  "through_crack_orientations_deg": {
    "die_005": 45.2,
    "die_018": 132.7
  },
  "surface_scratch_die_ids": ["die_007", "die_022"],
  "surface_scratch_orientations_deg": {
    "die_007": 153.4,
    "die_022": 18.1
  },
  "micro_defect_die_ids": ["die_008", "die_024"],
  "micro_defect_centroids_xy": {
    "die_008": [215.4, 231.8],
    "die_024": [182.0, 237.2]
  },
  "moderate_particle_die_ids": ["die_002", "die_011"],
  "moderate_pit_die_ids": ["die_003", "die_012"],
  "critical_reject_ids": ["die_004", "die_019"],
  "critical_reject_relief": {
    "die_004": "particle",
    "die_019": "pit"
  },
  "total_defective_dies": 74,
  "largest_defect_die_id": "die_019",
  "largest_defect_area_px": 54600,
  "largest_defect_centroid_xy": [234.0, 220.5],
  "critical_group_mean_area_px": 23500.0
}
```

### Field & Evaluation Rules

- All die IDs must use canonical zero-padded names without file extension (`"die_001"` .. `"die_088"`), sorted lexicographically with no duplicates.
- The seven category sets (`clean_die_ids`, `through_crack_die_ids`, `surface_scratch_die_ids`, `micro_defect_die_ids`, `moderate_particle_die_ids`, `moderate_pit_die_ids`, `critical_reject_ids`) must be pairwise disjoint and partition all 88 dies **exactly** (`F1 = 1.0` on every category).
- `through_crack_orientations_deg` must cover every through-crack die with each axial angle within **<= 2.0 degrees** modulo `180°` of ground truth.
- `surface_scratch_orientations_deg` must cover every surface-scratch die with each axial angle within **<= 3.0 degrees** modulo `180°` of ground truth.
- `micro_defect_centroids_xy` must cover every micro-defect die with each Euclidean centroid error within **<= 6.0 pixels** of ground truth.
- `critical_reject_relief` must match ground truth (`"particle"` vs `"pit"`) **exactly** across all dies in `critical_reject_ids`.
- `total_defective_dies` and `largest_defect_die_id` must match ground truth **exactly**.
- `largest_defect_area_px` and `critical_group_mean_area_px` must each be within **<= 4.5% relative error** of expert-validated SEM mask ground truth.
- `largest_defect_centroid_xy` must be within **<= 4.5 pixels** Euclidean distance of expert-validated SEM mask ground truth.
- Passing all criteria yields binary reward `1`; failing any criterion yields `0`.

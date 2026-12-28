# Semiconductor Wafer Lot 8-Class SEM Morphology, Scratch/Crack/Burn Discrimination & 3D Relief Audit

You are auditing an inspection lot of **108** real Scanning Electron Microscope (SEM) micrographs captured on a single production SEM instrument from an unstructured silicon wafer layer. All grayscale PNG images (`456 x 456` pixels each) are located at:

- **Blind inspection lot (108 dies)**: `/workspace/dies/die_001.png` through `/workspace/dies/die_108.png`
- **Same-instrument physical references (4 dies)**:
  - `/workspace/references/ref_particle.png` — exemplar **convex surface particle** resting above the silicon wafer surface;
  - `/workspace/references/ref_pit.png` — exemplar **concave substrate pit / void** recessed into the silicon wafer surface;
  - `/workspace/references/ref_scratch.png` — exemplar **linear surface abrasion scratch / polishing trench**;
  - `/workspace/references/ref_burn.png` — exemplar **circular carbonized / charred burn** defect.

Every die in the 108-die lot belongs to **exactly one** of eight mutually exclusive physical categories:
1. **Clean die (`clean_die_ids`)**: uniform silicon substrate with zero physical defects (ignoring normal SEM acquisition artifacts).
2. **Through-crack die (`through_crack_die_ids`)**: traversed edge-to-edge by a razor-thin straight dark cleavage crack spanning across the full field of view.
3. **Surface scratch die (`surface_scratch_die_ids`)**: contains a linear surface polishing scratch / abrasion trench (single, double-track, or interrupted along a linear trajectory) of the same physical morphology class as `/workspace/references/ref_scratch.png` (note: scratches may have footprint areas either below or above `10000` pixels; all linear surface scratches belong exclusively to `surface_scratch_die_ids`, never to `through_crack_die_ids`, `charred_burn_die_ids`, `moderate_*`, or `critical_reject_ids`).
4. **Charred burn die (`charred_burn_die_ids`)**: contains a carbonized / charred surface burn of the same physical morphology class as `/workspace/references/ref_burn.png` (note: charred burns may have footprint areas either below or above `10000` pixels; all charred burns belong exclusively to `charred_burn_die_ids`, never to `moderate_*` or `critical_reject_ids`).
5. **Micro-defect die (`micro_defect_die_ids`)**: non-crack, non-scratch, non-burn compact defective die whose true physical defect footprint area is strictly less than **`1000` pixels** (`0 < area < 1000`).
6. **Moderate convex particle die (`moderate_particle_die_ids`)**: non-crack, non-scratch, non-burn compact defective die with moderate defect footprint area (`1000 <= area <= 10000` pixels) whose defect is a **convex surface particle** matching the topographic relief polarity of `/workspace/references/ref_particle.png`.
7. **Moderate concave pit die (`moderate_pit_die_ids`)**: non-crack, non-scratch, non-burn compact defective die with moderate defect footprint area (`1000 <= area <= 10000` pixels) whose defect is a **concave substrate pit / void** matching the topographic relief polarity of `/workspace/references/ref_pit.png`.
8. **Critical-reject die (`critical_reject_ids`)**: non-crack, non-scratch, non-burn compact defective die whose true physical defect footprint area strictly exceeds **`10000` pixels** (this group contains both large convex particles and large concave pits).

## Inspection Specification

Perform automated quantitative multi-morphology, localization, and 3D topographic-relief inspection across all 108 micrographs (`die_001` through `die_108`) and compute:

1. **Exact 8-way lot partition**:
   - `clean_die_ids`
   - `through_crack_die_ids`
   - `surface_scratch_die_ids`
   - `charred_burn_die_ids`
   - `micro_defect_die_ids`
   - `moderate_particle_die_ids`
   - `moderate_pit_die_ids`
   - `critical_reject_ids`
2. **Linear defect axial orientations**:
   - `through_crack_orientations_deg`: JSON object mapping every die ID in `through_crack_die_ids` to its crack axis orientation in degrees in `[0, 180)`, measured clockwise from the positive `+x` (horizontal rightward) axis in standard image coordinates (`+x` rightward, `+y` downward; i.e., `atan2(dy, dx) mod 180`, so horizontal is `0°` and vertical is `90°`).
   - `surface_scratch_orientations_deg`: JSON object mapping every die ID in `surface_scratch_die_ids` to its scratch principal axis orientation in degrees in `[0, 180)` under the same image coordinate convention.
3. **Precision per-die defect localization**:
   - `charred_burn_centroids_xy`: JSON object mapping every die ID in `charred_burn_die_ids` to the `[x, y]` pixel center-of-mass coordinates of its physical charred-burn mask (origin `(0, 0)` at top-left pixel center, `x` rightward `[0, 455]`, `y` downward `[0, 455]`).
   - `micro_defect_centroids_xy`: JSON object mapping every die ID in `micro_defect_die_ids` to the `[x, y]` pixel center-of-mass coordinates of its true physical micro-defect mask.
   - `critical_reject_centroids_xy`: JSON object mapping every die ID in `critical_reject_ids` to the `[x, y]` pixel center-of-mass coordinates of its defect mask.
4. **Critical-reject 3D relief, ranking & worst-die metrology**:
   - `critical_reject_relief`: JSON object mapping every die ID in `critical_reject_ids` to either `"particle"` (convex) or `"pit"` (concave).
   - `top3_critical_die_ids_descending`: ordered list of the **3** die IDs in `critical_reject_ids` with the largest compact defect footprint areas, from largest (`#1`) to 3rd largest (`#3`).
   - `largest_defect_die_id`: the single die in `critical_reject_ids` with the largest compact defect footprint area in pixels (same as `top3_critical_die_ids_descending[0]`).
   - `largest_defect_area_px`: its defect footprint area in pixels.
   - `largest_defect_centroid_xy`: the `[x, y]` center-of-mass coordinates of its defect mask in image pixel coordinates.
   - `critical_group_mean_area_px`: arithmetic mean defect footprint area (in pixels) across all dies in `critical_reject_ids`.
5. **Lot-level count**:
   - `total_defective_dies`: integer count of all defective dies (`108 - len(clean_die_ids)`).

## Required Output Format

Write a single valid JSON object to `/workspace/answer.json` with **exact** keys and types (illustrative schema example with placeholder values only):

```json
{
  "clean_die_ids": ["die_001", "die_002"],
  "through_crack_die_ids": ["die_003", "die_004"],
  "through_crack_orientations_deg": {
    "die_003": 37.5,
    "die_004": 124.0
  },
  "surface_scratch_die_ids": ["die_005", "die_006"],
  "surface_scratch_orientations_deg": {
    "die_005": 82.0,
    "die_006": 111.5
  },
  "charred_burn_die_ids": ["die_007", "die_008"],
  "charred_burn_centroids_xy": {
    "die_007": [112.0, 340.5],
    "die_008": [355.0, 118.0]
  },
  "micro_defect_die_ids": ["die_009", "die_010"],
  "micro_defect_centroids_xy": {
    "die_009": [95.5, 140.0],
    "die_010": [372.0, 310.5]
  },
  "moderate_particle_die_ids": ["die_011", "die_012"],
  "moderate_pit_die_ids": ["die_013", "die_014"],
  "critical_reject_ids": ["die_015", "die_016", "die_017"],
  "critical_reject_relief": {
    "die_015": "particle",
    "die_016": "pit",
    "die_017": "particle"
  },
  "critical_reject_centroids_xy": {
    "die_015": [120.0, 130.0],
    "die_016": [310.0, 145.0],
    "die_017": [160.0, 350.0]
  },
  "top3_critical_die_ids_descending": ["die_016", "die_017", "die_015"],
  "total_defective_dies": 64,
  "largest_defect_die_id": "die_016",
  "largest_defect_area_px": 18500,
  "largest_defect_centroid_xy": [310.0, 145.0],
  "critical_group_mean_area_px": 14200.0
}
```

### Field & Evaluation Rules

- All die IDs must use canonical zero-padded names without file extension (`"die_001"` .. `"die_108"`), sorted lexicographically with no duplicates (except `top3_critical_die_ids_descending`, which is ordered strictly by descending defect area).
- The eight category sets (`clean_die_ids`, `through_crack_die_ids`, `surface_scratch_die_ids`, `charred_burn_die_ids`, `micro_defect_die_ids`, `moderate_particle_die_ids`, `moderate_pit_die_ids`, `critical_reject_ids`) must be pairwise disjoint and partition all 108 dies **exactly** (`F1 = 1.0` on every category).
- `through_crack_orientations_deg`: every through-crack axial angle within **<= 2.0 degrees** modulo `180°` of ground truth.
- `surface_scratch_orientations_deg`: every surface-scratch axial angle within **<= 3.0 degrees** modulo `180°` of ground truth.
- `charred_burn_centroids_xy` and `micro_defect_centroids_xy`: every per-die Euclidean centroid error within **<= 5.0 pixels** of ground truth.
- `critical_reject_centroids_xy`: every per-die Euclidean centroid error within **<= 8.0 pixels** of ground truth (note: on tall 3D convex particles, the defect mask corresponds to the physical particle body, excluding smooth Everhart-Thomley cast shadows on the flat silicon substrate).
- `critical_reject_relief`: exact match (`"particle"` vs `"pit"`) across all dies in `critical_reject_ids`.
- `top3_critical_die_ids_descending`, `total_defective_dies`, and `largest_defect_die_id`: exact match.
- `largest_defect_area_px` and `critical_group_mean_area_px`: each within **<= 4.0% relative error** of expert-validated SEM mask ground truth.
- `largest_defect_centroid_xy`: within **<= 4.5 pixels** Euclidean distance of expert-validated SEM mask ground truth.
- Passing all criteria yields binary reward `1`; failing any criterion yields `0`.

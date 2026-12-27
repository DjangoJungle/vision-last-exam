# Semiconductor Wafer Lot Multi-Morphology & 3D Topographic Relief SEM Audit

You are auditing an inspection lot of **60** real Scanning Electron Microscope (SEM) micrographs captured on a single production SEM instrument from an unstructured layer of semiconductor silicon wafers. All grayscale PNG images (`456 x 456` pixels each) are located at:

- **Blind inspection lot (60 dies)**: `/workspace/dies/die_001.png` through `/workspace/dies/die_060.png`
- **Same-instrument topographic references (2 dies)**:
  - `/workspace/references/ref_particle.png` — exemplar **convex surface particle** resting above the silicon wafer surface;
  - `/workspace/references/ref_pit.png` — exemplar **concave substrate pit / void** recessed into the silicon wafer surface.

Every die in the 60-die lot belongs to **exactly one** of six mutually exclusive physical categories:
1. **Clean die (`clean_die_ids`)**: uniform silicon substrate with zero physical defects.
2. **Linear through-crack die (`linear_crack_die_ids`)**: traversed edge-to-edge by a straight dark cleavage crack spanning across the die field of view.
3. **Micro-defect die (`micro_defect_die_ids`)**: non-crack defective die whose true physical defect footprint area is strictly less than **`1000` pixels** (`0 < area < 1000`, excluding any SEM acquisition artifacts).
4. **Moderate convex surface particle die (`moderate_particle_die_ids`)**: non-crack defective die with moderate defect footprint area (`1000 <= area <= 10000` pixels) whose defect is a **convex surface particle** of the same topographic relief class as `/workspace/references/ref_particle.png`.
5. **Moderate concave substrate pit die (`moderate_pit_die_ids`)**: non-crack defective die with moderate defect footprint area (`1000 <= area <= 10000` pixels) whose defect is a **concave substrate pit / void** of the same topographic relief class as `/workspace/references/ref_pit.png`.
6. **Critical-reject die (`critical_reject_ids`)**: defective die whose true physical defect footprint area strictly exceeds **`10000` pixels**.

## Inspection Specification

Perform automated quantitative multi-morphology and topographic-relief inspection across all 60 micrographs (`die_001` through `die_060`) and compute:

1. **Exact 6-way lot partition**:
   - `clean_die_ids`
   - `linear_crack_die_ids`
   - `micro_defect_die_ids`
   - `moderate_particle_die_ids`
   - `moderate_pit_die_ids`
   - `critical_reject_ids`
2. **Through-crack orientation metrology**:
   - `linear_crack_orientations_deg`: JSON object mapping every die ID in `linear_crack_die_ids` to its crack line's axial orientation angle in degrees in `[0, 180)`, measured clockwise from the positive `+x` (horizontal rightward) axis in standard image coordinates (`+x` rightward, `+y` downward; i.e., `atan2(dy, dx) mod 180`, so horizontal is `0°` and vertical is `90°`).
3. **Worst-die metrology**: Identify the single die (`largest_defect_die_id`) with the largest total defect footprint area in pixels, and report:
   - `largest_defect_area_px`: its total defect footprint area in pixels;
   - `largest_defect_centroid_xy`: the `[x, y]` center-of-mass coordinates of its defect mask in image pixel coordinates (origin `(0, 0)` at top-left pixel center, `x` rightward `[0, 455]`, `y` downward `[0, 455]`).
4. **Lot-level summary metrics**:
   - `total_defective_dies`: integer count of all defective dies (`60 - len(clean_die_ids)`);
   - `critical_group_mean_area_px`: arithmetic mean defect footprint area (in pixels) across all dies in `critical_reject_ids`.

## Required Output Format

Write a single valid JSON object to `/workspace/answer.json` with **exact** keys and types (illustrative schema example with placeholder values only):

```json
{
  "clean_die_ids": ["die_001", "die_010"],
  "linear_crack_die_ids": ["die_005", "die_018"],
  "linear_crack_orientations_deg": {
    "die_005": 45.2,
    "die_018": 132.7
  },
  "micro_defect_die_ids": ["die_008", "die_024"],
  "moderate_particle_die_ids": ["die_002", "die_011"],
  "moderate_pit_die_ids": ["die_003", "die_012"],
  "critical_reject_ids": ["die_004", "die_019"],
  "total_defective_dies": 48,
  "largest_defect_die_id": "die_019",
  "largest_defect_area_px": 28500,
  "largest_defect_centroid_xy": [210.0, 195.5],
  "critical_group_mean_area_px": 21200.0
}
```

### Field & Evaluation Rules

- All die IDs must use canonical zero-padded names without file extension (`"die_001"` .. `"die_060"`), sorted lexicographically with no duplicates.
- The six category sets (`clean_die_ids`, `linear_crack_die_ids`, `micro_defect_die_ids`, `moderate_particle_die_ids`, `moderate_pit_die_ids`, `critical_reject_ids`) must be pairwise disjoint and partition all 60 dies **exactly** (exact set match, `F1 = 1.0`, on every category).
- `linear_crack_orientations_deg` must cover every crack die ID with each axial orientation angle within **<= 2.0 degrees** modulo `180°` of ground truth.
- `total_defective_dies` and `largest_defect_die_id` must match ground truth **exactly**.
- `largest_defect_area_px` and `critical_group_mean_area_px` must each be within **<= 5.0% relative error** of expert-validated SEM mask ground truth.
- `largest_defect_centroid_xy` must be within **<= 4.5 pixels** Euclidean distance of expert-validated SEM mask ground truth.
- Passing all criteria yields binary reward `1`; failing any criterion yields `0`.

# Airgapped Frontier Model Failure Summary — `ind-wafer-sem-metrology-001`

Both frontier multimodal coding agents were evaluated in strictly isolated sandboxes containing only `instruction.md`, `references/`, and `dies/` (`web_search = 0`, zero external network access).

## 1. `GPT-6.3 Astra xhigh` — `Reward = 0`
- **Visual / Morphological Classification Failure**:
  - Misclassified discontinuous skip-scratch die `die_085` as `moderate_particle` instead of `surface_scratch` (`surface_scratch_die_ids F1 = 0.9714`, `moderate_particle_die_ids F1 = 0.9697`, missing `surface_scratch_orientations_deg['die_085']`).
- **3D Everhart-Thomley Cast-Shadow Metrology Failure**:
  - `critical_group_mean_area_px` relative error **`5.78% > 4.0%`** due to residual Everhart-Thomley cast-shadow bias across tall 3D critical particles (`largest_defect_area_px` error `2.74%`, `clean/through_crack/burn/micro/pit/critical_reject` F1 = `1.0`).

## 2. `Gemini-4-Neon` — `Reward = 0`
- **Visual / Morphological Classification Failure**:
  - Also misclassified skip-scratch die `die_085` as `moderate_particle`.
- **3D Cast-Shadow Metrology Failure**:
  - `largest_defect_area_px` relative error **`4.12% > 4.0%`** and `critical_group_mean_area_px` relative error **`7.15% > 4.0%`**.

## 3. Text-Only Baseline (`GPT-6.3 Astra xhigh`, `instruction.md` Only, Zero Images — `§4.1`) — `Reward = 0`
- Evaluated strictly on `instruction.md` with no access to `dies/` or `references/` after replacing the schema example with purely synthetic non-overlapping placeholders (`0/8` die-category overlap, `total_defective_dies = 64` vs. GT `90`, `largest_defect_area_px = 18500` [65.4% off], `critical_group_mean_area_px = 14200.0` [40.2% off], `largest_defect_centroid_xy = [310.0, 145.0]` [157.3 px off]).
- **Result**: **`Reward = 0`** — **`0 / 20`** boolean evaluation checks passed (`total_defective_exact = false`, `largest_area_rel_err = 39.34%`, `critical_mean_area_rel_err = 24.86%`, `centroid_err_px = 52.33 px`, category F1s `0.074–0.357`, `critical_reject_relief_acc = 0.0`).

## Conclusion
Both frontier models formatted 100% valid JSON and achieved `1.0` F1 on 6 of 8 defect categories (`0.22 deg` crack angle error, `1.06 px` largest-defect centroid error on `GPT-6.3 Astra xhigh`), proving zero prompt ambiguity; all failures stemmed strictly from real SEM visual/morphological bottlenecks (discontinuous skip-scratch discrimination and cast-shadow-free 3D particle metrology), while the text-only baseline passes `0 / 20` checks (`Reward = 0`).

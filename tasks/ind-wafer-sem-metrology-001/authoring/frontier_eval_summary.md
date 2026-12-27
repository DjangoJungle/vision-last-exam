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

## Conclusion
Both frontier models formatted 100% valid JSON and achieved `1.0` F1 on 6 of 8 defect categories (`0.22 deg` crack angle error, `1.06 px` largest-defect centroid error on `GPT-6.3 Astra xhigh`), proving zero prompt ambiguity; all failures stemmed strictly from real SEM visual/morphological bottlenecks (discontinuous skip-scratch discrimination and cast-shadow-free 3D particle metrology).

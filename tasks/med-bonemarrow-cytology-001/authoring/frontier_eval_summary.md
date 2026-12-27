# Airgapped Frontier Model Failure Summary — `med-bonemarrow-cytology-001`

Both frontier multimodal coding agents were evaluated in strictly isolated sandboxes containing only `instruction.md`, `references/`, and `smears/` (`web_search = 0`, no external network or dataset access).

## 1. `GPT-6.3 Astra xhigh` — `Reward = 0` (`15 / 18`, `83.3%`)
- **Failed smears**:
  - `smear_11`: predicted `promyelocyte`, GT `myelocyte` (mistook bright intranuclear optical speck for a prominent promyelocytic nucleolus despite condensed chromatin and secondary granulation).
  - `smear_17`: predicted `monocyte`, GT `promyelocyte` (mistook prominent round nucleolus inside eccentric nucleus for a cytoplasmic vacuole, missing coarse azurophilic primary granulation — a clinically critical false negative on immature myeloid precursors).
  - `smear_18`: predicted `myelocyte`, GT `promyelocyte` (under-called coarse primary azurophilic granules + Golgi clearing as a mature myelocyte).
- **`immature_myeloid_alert_ids`**: predicted `['smear_01', 'smear_11', 'smear_12', 'smear_15']` vs. GT `['smear_01', 'smear_12', 'smear_15', 'smear_17', 'smear_18']`.

## 2. `Gemini-4-Neon` — `Reward = 0` (`14 / 18`, `77.8%`)
- **Failed smears**:
  - `smear_03`: predicted `plasma_cell`, GT `monocyte` (confused vacuolated monocytic cytoplasm with eccentric plasma-cell morphology despite lacking cartwheel chromatin and perinuclear Golgi hof).
  - `smear_11`: predicted `promyelocyte`, GT `myelocyte`.
  - `smear_17`: predicted `monocyte`, GT `promyelocyte`.
  - `smear_18`: predicted `myelocyte`, GT `promyelocyte`.
- **`immature_myeloid_alert_ids`**: predicted `['smear_01', 'smear_11', 'smear_12', 'smear_15']` vs. GT `['smear_01', 'smear_12', 'smear_15', 'smear_17', 'smear_18']`.

## Conclusion
Both frontier flagship models formatted valid JSON and accurately identified mature eosinophils, erythroblasts, metamyelocytes, plasma cells, and myeloblasts, proving zero prompt ambiguity; all errors stemmed strictly from fine-grained clinical cytomorphological perception along the myeloid maturation axis (`promyelocyte` vs. `myelocyte` vs. `monocyte`).

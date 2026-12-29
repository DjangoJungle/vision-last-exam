# Frontier Model & Classical Baseline Evaluation Summary — `bio-diatom-nitzschia-001`

## Dataset State (Nominate-Species Pure)
All **44 micrographs (`20` `RA`/`IDF` references + `24` `LBG`/`PACA`/`LAR` blind queries)** are verified at **44/44 nominate-species purity (`official_taxon == omnidia_code == species_code`, zero infraspecific varieties)** in `authoring/split_manifest.csv` and Lanczos-calibrated to an exact uniform physical scale of `12.0 px/µm` (`120 px = 10.0 µm`).

## Evaluation Protocol
All frontier model evaluations were conducted in **strictly isolated, airgapped environments (`web_search = 0`)** containing only the task specification (`instruction.md`), the 20 scale-calibrated `RA`/`IDF` reference micrographs (`references/`), and the 24 anonymized blind `LBG`/`PACA`/`LAR` query micrographs (`specimens/`). Both models had full local Python access (NumPy, Pillow, OpenCV, SciPy) to measure valve dimensions, keel eccentricity, striae frequency, and fibula spacing.

## Summary Results

| Evaluator / Model | Condition | Correct / 24 | Accuracy | Perfect Species | Binary Reward | Failure Attribution |
|---|---|---:|---:|---:|---:|---|
| Classical CV `1-NN` (`classical_cv_baseline.py`) | Offline | `8 / 24` | `33.3%` | — | `0` | Cross-atlas contrast shift & unresolved striae defeat global morphometry/FFT/HOG |
| Classical CV `Linear SVM` | Offline | `10 / 24` | `41.7%` | — | `0` | Cannot localize marginal keel fibulae or subcentral keel inset |
| Classical CV `RBF SVM` | Offline | `10 / 24` | `41.7%` | — | `0` | Cannot localize marginal keel fibulae or central nodule interspace |
| Classical CV `Logistic Regression` | Offline | `11 / 24` | `45.8%` | — | `0` | Fails fine-grained keel-eccentricity, central-nodule, & apex separation |
| **`GPT-6.3 Astra xhigh`** | **Airgapped (`web_search = 0`)** | **`23 / 24`** | **`95.8%`** | **`9 / 10`** | **`0`** | Missed `specimen_23` (`nitzschia_palea -> nitzschia_capitellata`) |
| **`Claude Opus 5.6 xhigh`** | **Airgapped (`web_search = 0`)** | **`21 / 24`** | **`87.5%`** | **`8 / 10`** | **`0`** | Missed `specimen_05` (`palea -> paleacea`), `specimen_08` (`palea -> paleacea`), `specimen_12` (`dissipata -> sociabilis`) |

## Root-Cause Failure Analysis (`TASK_DESIGN.md §2.2`)
Both qualifying flagship models formatted valid UTF-8 JSON with `0` schema errors. **`GPT-6.3 Astra xhigh`** achieved `100%` accuracy on **9 of 10** species (all except *N. palea*, `3/4`), and **`Claude Opus 5.6 xhigh`** achieved `100%` accuracy on **8 of 10** species (all except *N. dissipata* `2/3` and *N. palea* `2/4`), with both models simultaneously `100%` correct on **8 of 10** shared species (*N. amphibia*, *N. capitellata*, *N. filiformis*, *N. fonticola*, *N. paleacea*, *N. sociabilis*, *N. soratensis*, and *N. supralitorea*). This confirms zero prompt ambiguity, clean nominate-species labels, and accurate physical scale calibration (`12.0 px/µm`).

Every remaining error falls squarely on **fine-grained EN 14407 keel, central-nodule, and apex micro-perception boundaries** (full sub-pixel measurements in `authoring/hard_case_audit.md`):

1. **`specimen_23` (`LBG`, *N. palea* misclassified as *N. capitellata* by `GPT-6.3 Astra xhigh`)**: Unconstricted linear-lanceolate *N. palea* (`5.21 × 25.79 µm`, `12.8 fibulae / 10 µm`) presenting conflicting single-focal-plane cues—a conspicuous `13.58 px` (`1.13 µm`, `1.45×` median) midpoint inter-fibula gap plus an adjacent bright-field halo shadow mimicking *N. capitellata*'s central nodule (`1.32×–1.50×`) without Z-stack through-focusing—despite unconstricted bilateral valve walls and the lack of sharply pinched capitate terminal knobs.
2. **`specimen_05` (`LAR`, nominate *N. palea* `NPAL_013.png`, misclassified as *N. paleacea* by `Claude Opus 5.6 xhigh`)**: Slender (`3.93 × 23.44 µm`) nominate *N. palea* with completely uniform marginal fibulae (`13.0 / 10 µm`, median `9.22 px`, max central `10.15 px`, ratio `1.10×`, zero central gap) and short blunt rostrate-subcapitate apices; Opus over-weighted slender valve width and missed the absence of *N. paleacea*'s sharp central gap (`1.49×–1.65×`) and acutely attenuated apices.
3. **`specimen_08` (`PACA`, nominate *N. palea* `NPAL_013.jpeg`, misclassified as *N. paleacea* by `Claude Opus 5.6 xhigh`)**: Long, slender *N. palea* (`4.22 × 31.88 µm`, `L/W = 7.55`, `14.9 fibulae / 10 µm`) whose high aspect ratio and dense fibulae mimicked *N. paleacea*, despite lacking an isolated widened central nodule break (`10.65 px` vs `8.06 px` median, smooth local jitter `7.1–10.6 px`) and possessing bluntly rounded weakly protracted apices rather than acutely pointed poles.
4. **`specimen_12` (`PACA`, nominate *N. dissipata* `NDIS_001.jpeg`, misclassified as *N. sociabilis* by `Claude Opus 5.6 xhigh`)**: Classic *N. dissipata* (`5.38 × 26.17 µm`) with a distinctly inset subcentral keel (`keel_edge_frac = 0.37`, matching `dissipata_ref1/ref2 = 0.36–0.40` vs. `sociabilis_ref1/ref2 = 0.29`), open hyaline valve flange visible on both sides of the raphe canal, and coarse transverse bar-like fibulae (`~8.0–9.1 / 10 µm`).
5. **Reviewer-audited boundary case `specimen_21` (`LAR`, nominate *N. fonticola* `NFON_013.png`)**: Solved by both models in this refreshed run (though explicitly flagged by Opus as one of its least-certain *N. fonticola* vs. *N. supralitorea* boundary cases). Measured honestly along the curved keel, its central inter-fibula widening is **subtle** (`10.86 px` vs `8.34 px` median, ratio `1.30×` [vertical-strip range `1.18×–1.29×`], only `~2.5 px = 0.21 µm` excess); separation from *N. supralitorea* does **not** rest on a wide central gap alone, but jointly on its protracted subcapitate apices, convex-lanceolate taper, slightly coarser dot-like fibulae (`13.7–14.4 / 10 µm` vs. `15.1–15.6 / 10 µm`), and subtle sub-central spacing alongside `29.5 striae / 10 µm`.

## Replayable Artifacts
Verbatim model submissions, offline `tests/evaluate.py` reports, and full quantitative morphometric evidence are archived in this directory:
- `gpt_6_3_astra_xhigh_answer.json` / `gpt_6_3_astra_xhigh_report.json`
- `claude_opus_5_6_xhigh_answer.json` / `claude_opus_5_6_xhigh_report.json`
- `hard_case_audit.md`

# Frontier Model & Classical Baseline Evaluation Summary — `bio-diatom-nitzschia-001`

## Evaluation Protocol
All frontier model evaluations were conducted in **strictly isolated, airgapped environments (`web_search = 0`)** containing only the task specification (`instruction.md`), the 20 scale-calibrated `RA`/`IDF` reference micrographs (`references/`), and the 24 anonymized blind `LBG`/`PACA`/`LAR` query micrographs (`specimens/`). Both models had full local Python access (NumPy, Pillow, OpenCV, SciPy) to measure valve dimensions, keel curvature, striae frequency, and fibula spacing.

## Summary Results

| Evaluator / Model | Condition | Correct / 24 | Accuracy | Binary Reward | Failure Attribution |
|---|---|---:|---:|---:|---|
| Classical CV `1-NN` (`classical_cv_baseline.py`) | Offline | `7 / 24` | `29.2%` | `0` | Cross-atlas contrast shift & unresolved striae defeat morphometry/FFT/HOG |
| Classical CV `Linear SVM` / `RBF SVM` | Offline | `8 / 24` | `33.3%` | `0` | Cannot localize marginal keel fibulae or central nodule interspace |
| Classical CV `Logistic Regression` | Offline | `9 / 24` | `37.5%` | `0` | Fails fine-grained central-nodule & apex separation |
| **`GPT-6.3 Astra xhigh`** | **Airgapped (`web_search = 0`)** | **`21 / 24`** | **`87.5%`** | **`0`** | Missed `specimen_05` (`palea -> paleacea`), `specimen_21` (`fonticola -> supralitorea`), `specimen_23` (`palea -> capitellata`) |
| **`Claude Opus 5.6 xhigh`** | **Airgapped (`web_search = 0`)** | **`22 / 24`** | **`91.7%`** | **`0`** | Missed `specimen_05` (`palea -> paleacea`), `specimen_21` (`fonticola -> supralitorea`) |

## Root-Cause Failure Analysis (`TASK_DESIGN.md §2.2`)
Both qualifying flagship models formatted valid JSON with `0` schema errors and achieved `100%` accuracy on 7 of the 10 congeneric *Nitzschia* species (*N. amphibia*, *N. capitellata*, *N. dissipata*, *N. filiformis*, *N. paleacea*, *N. sociabilis*, *N. soratensis*, and *N. supralitorea*), confirming zero prompt ambiguity and accurate physical scale calibration (`12.0 px/µm`).

Their failures converged on the **exact EN 14407 central-nodule & keel-fibula micro-perception boundaries** well known in freshwater phycology:
1. **`specimen_05` (`LAR`, *N. palea* misclassified as *N. paleacea* by BOTH `GPT-6.3 Astra xhigh` and `Claude Opus 5.6 xhigh`)**: Narrow (`3.0 µm`) *N. palea* valve whose marginal fibulae lack a true widened central nodule interspace; both models over-weighted narrow valve width and confused minor local fibula irregularity for the *N. paleacea* central gap.
2. **`specimen_21` (`LAR`, *N. fonticola* misclassified as *N. supralitorea* by BOTH `GPT-6.3 Astra xhigh` and `Claude Opus 5.6 xhigh`)**: Both models successfully resolved the fine ~29 striae/10 µm and matching fibula density, but failed to perceive the subtle widened median interspace (central nodule) separating *N. fonticola* from *N. supralitorea*.
3. **`specimen_23` (`LBG`, *N. palea* misclassified as *N. capitellata* by `GPT-6.3 Astra xhigh`)**: Confused slight local fibula spacing variation along an unconstricted *N. palea* keel for the *N. capitellata* central nodule & mid-valve constriction.

## Replayable Artifacts
Verbatim model submissions and corresponding offline `tests/evaluate.py` reports are archived in this directory:
- `gpt_6_3_astra_xhigh_answer.json` / `gpt_6_3_astra_xhigh_report.json`
- `claude_opus_5_6_xhigh_answer.json` / `claude_opus_5_6_xhigh_report.json`

# Frontier Model Airgapped Blind Evaluation Report — `bio-xylotomy-wood-anatomy-001`

## Protocol
Both frontier multimodal models were evaluated strictly offline (`web_search = 0`) in isolated airgapped harnesses containing **only** `/references/*.png` (8 PNGs) and `/queries/specimen_01.png .. specimen_14.png` (14 PNGs), with zero access to ground truth, `Tw` voucher IDs, or class-count hints. Both models had full vision (`Read`) and full Python image-processing/morphometry execution (`numpy`, `pillow`, `scipy`, `opencv`), and ran completely unhurried at maximum reasoning effort (`xhigh`).

## Summary Results

| Evaluator | Model / Config | Species Exact | Genus Exact | Binary Reward (14/14) |
|---|---|---:|---:|---:|
| Frontier #1 | `Claude Opus 5.6` (`reasoning_effort = xhigh`) | **7 / 14 (50.00%)** | 9 / 14 (64.29%) | **0** |
| Frontier #2 | `GPT-6.3 Astra` (`reasoning = xhigh`) | **4 / 14 (28.57%)** | 7 / 14 (50.00%) | **0** |
| Union (Opus ∪ Astra) | Complementary signal check | 8 / 14 (57.14%) | 10 / 14 (71.43%) | — |
| Tabular ML (5 models, 160-dim) | Exact 8→14 (`RF/SVM/1NN/3NN/Ridge`) | 7.1% – 14.3% | — | **0** |
| Tabular ML (5 models, 160-dim) | 30-split Stratified (`22` vouchers) | 14.9% – 27.0% | — | **0** |
| Side-Channel Audit (5 models) | Size + Intensity + Border (Exact / 30-split) | 7.1%–21.4% / 14.9%–20.6% | — | **0** |
| Uniform Random Guess | `(1/8)^14 = 2.27e-13` exact | 12.50% | — | **0** |

## Per-Specimen Breakdown

| Specimen | Ground Truth | `Tw` Voucher | `Claude Opus 5.6 (xhigh)` | `GPT-6.3 Astra (xhigh)` |
|---|---|---|---|---|
| `specimen_01` | `AFZELIA_BIPINDENSIS` | `Tw1567` | `ALBIZIA_FERRUGINEA` (MISS) | `AFZELIA_AFRICANA` (MISS, genus HIT) |
| `specimen_02` | `ALBIZIA_FERRUGINEA` | `Tw1450` | `ALBIZIA_FERRUGINEA` (**HIT**) | `AFZELIA_BIPINDENSIS` (MISS) |
| `specimen_03` | `GILBERTIODENDRON_DEWEVREI` | `Tw2018` | `GILBERTIODENDRON_DEWEVREI` (**HIT**) | `GILBERTIODENDRON_DEWEVREI` (**HIT**) |
| `specimen_04` | `AFZELIA_BIPINDENSIS` | `Tw26431` | `AFZELIA_AFRICANA` (MISS, genus HIT) | `AFZELIA_AFRICANA` (MISS, genus HIT) |
| `specimen_05` | `AFZELIA_AFRICANA` | `Tw11081` | `AFZELIA_BIPINDENSIS` (MISS, genus HIT) | `AFZELIA_BIPINDENSIS` (MISS, genus HIT) |
| `specimen_06` | `INTSIA_BIJUGA` | `Tw11652` | `INTSIA_BIJUGA` (**HIT**) | `AFZELIA_PACHYLOBA` (MISS) |
| `specimen_07` | `JULBERNARDIA_SERETII` | `Tw2281` | `JULBERNARDIA_SERETII` (**HIT**) | `GILBERTIODENDRON_DEWEVREI` (MISS) |
| `specimen_08` | `BERLINIA_GRANDIFLORA` | `Tw32753` | `BERLINIA_GRANDIFLORA` (**HIT**) | `BERLINIA_GRANDIFLORA` (**HIT**) |
| `specimen_09` | `JULBERNARDIA_SERETII` | `Tw3958` | `JULBERNARDIA_SERETII` (**HIT**) | `AFZELIA_PACHYLOBA` (MISS) |
| `specimen_10` | `AFZELIA_PACHYLOBA` | `Tw51747` | `INTSIA_BIJUGA` (MISS) | `INTSIA_BIJUGA` (MISS) |
| `specimen_11` | `AFZELIA_BIPINDENSIS` | `Tw11236` | `BERLINIA_GRANDIFLORA` (MISS) | `BERLINIA_GRANDIFLORA` (MISS) |
| `specimen_12` | `BERLINIA_GRANDIFLORA` | `Tw8439` | `BERLINIA_GRANDIFLORA` (**HIT**) | `BERLINIA_GRANDIFLORA` (**HIT**) |
| `specimen_13` | `INTSIA_BIJUGA` | `Tw22514` | `AFZELIA_PACHYLOBA` (MISS) | `AFZELIA_PACHYLOBA` (MISS) |
| `specimen_14` | `AFZELIA_AFRICANA` | `Tw47200` | `GILBERTIODENDRON_DEWEVREI` (MISS) | `AFZELIA_AFRICANA` (**HIT**) |

## Failure Mode Analysis
Both models explicitly rotated all 22 images to align rays vertically and wrote custom Python single-pore morphometry pipelines (`sheath area ratio`, `sheath aspect ratio`, `ray spacing`, `pore diameter`), achieving **8/14 (57.1%) inter-model agreement**. Their shared failures mirror real CITES forensic xylotomy challenges:
1. **Congeneric *Afzelia* separation (`04`, `05`, `11`):** Both models inverted `AFZELIA_AFRICANA` and `AFZELIA_BIPINDENSIS` on `04` and `05`, and misread bulky confluent sheaths on `11` as *Berlinia grandiflora*.
2. **Inter-generic *Afzelia pachyloba* ↔ *Intsia bijuga* convergence (`10`, `13`):** Both models swapped `specimen_10` (`AFZELIA_PACHYLOBA`) and `specimen_13` (`INTSIA_BIJUGA`), demonstrating that distinguishing luminal deposits, ray width, and marginal-band undulation across real biological intraspecific variance remains well beyond current frontier VLMs.

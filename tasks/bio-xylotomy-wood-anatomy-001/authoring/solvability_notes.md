# Anatomical Solvability Notes — `bio-xylotomy-wood-anatomy-001`

## 1. Shared Guild & Why Simple Texture Shortcuts Fail
All 8 target species belong to tropical hardwood *Fabaceae* (*Detarioideae* + *Mimosoideae*) sharing the same macroscopic IAWA guild: diffuse-porous (`{5}`), $\le 5\text{ vessels/mm}^2$ (`{46}`), prominent bright lozenge-/winged-aliform paratracheal parenchyma (`{81}`/`{82}`), and marginal parenchyma bands (`{89}`). Because every voucher is imaged on the identical RMCA line-scanner rig (`1144 <= height <= 2756 px`), standardized to identical grayscale luminance (`mean = 128, std = 45`), and presented at natural arbitrary transverse compass angles, 160-dim tabular texture descriptors (GLCM + LBP + Radial FFT + GrayHist + Gradient Anisotropy) collapse to **7.1%–14.3%** exact accuracy (**14.9%–27.0%** 30-split mean), near the `12.5%` uniform random baseline.

## 2. Diagnostic IAWA Transverse Micro-Features (Per Species)
A trained xylotomist (or superhuman micro-perception VLM) resolves the 8 species by jointly integrating fine morphological traits that survive natural intraspecific tree-to-tree variation:

1. **`AFZELIA_AFRICANA`** (`Tw53917` ref; `specimen_05` `Tw11081`, `specimen_14` `Tw47200`):
   - Exclusively solitary or rare 2-vessel multiples (`{9}`), crisp horizontally elongated lozenge-to-winged aliform sheaths with sharp lateral points, conspicuous bright straight rays (`{115}`, 4–12/mm) with strong contrast against dark fiber ground, and fine continuous marginal parenchyma lines (`{89}`).
2. **`AFZELIA_BIPINDENSIS`** (`Tw2417` ref; `specimen_01` `Tw1567`, `specimen_04` `Tw26431`, `specimen_11` `Tw11236`):
   - Thick, bulky vasicentric-to-lozenge and locally confluent parenchyma (`{79}`, `{81}`, `{82}`, `{83}`) with diffuse-in-aggregates (`{77}`) speckles, broader/softer-contrast rays (`{115}`) compared to *A. africana*, and frequent 2–3 radial vessel multiples.
3. **`AFZELIA_PACHYLOBA`** (`Tw57069` ref; `specimen_10` `Tw51747`):
   - Slightly narrower vasicentric-lozenge sheaths (`{79}`, `{81}`), radial multiples of 4+ vessels present (`{10}`), denser fine-to-medium rays subtly deflecting around vessel sheaths, and closely spaced thin bright marginal bands (`{89}`).
4. **`ALBIZIA_FERRUGINEA`** (`Tw724` ref; `specimen_02` `Tw1450`):
   - Large, widely spaced pores (`{46}`), granular vasicentric-to-short-aliform parenchyma halos (`{79}`, `{81}`), very low-contrast fine rays (`{115}`) against relatively uniform fibrous ground tissue, and faint/intermittent marginal lines.
5. **`BERLINIA_GRANDIFLORA`** (`Tw22674` ref; `specimen_08` `Tw32753`, `specimen_12` `Tw8439`):
   - Very dense, fine rays ($\ge 12\text{/mm}$, `{116}`) of low contrast combined with broad, thick lozenge-aliform and tangentially confluent parenchyma sheaths (`{81}`, `{82}`, `{83}`) that often coalesce into short tangential chains.
6. **`GILBERTIODENDRON_DEWEVREI`** (`Tw332` ref; `specimen_03` `Tw2018`):
   - Compact, sharply pointed short-lozenge parenchyma (`{81}` without heavy confluence), moderate pore frequency (`{46}`/`{47}`, up to 5–20/mm²), dark fibrous growth-zone bands accompanied by subtle fine marginal lines, and fine beaded rays (`{115}`).
7. **`INTSIA_BIJUGA`** (`Tw22581` ref; `specimen_06` `Tw11652`, `specimen_13` `Tw22514`):
   - Characteristic bright/pale mineral or sulphur-yellow (appearing bright white/silver in grayscale) luminal deposits / tyloses inside many vessel cavities, radial multiples of 2–4 (`{10}`), prominent continuous wavy marginal parenchyma bands (`{89}`), and clearly defined rays (`{115}`).
8. **`JULBERNARDIA_SERETII`** (`Tw2285` ref; `specimen_07` `Tw2281`, `specimen_09` `Tw3958`):
   - Higher vessel frequency (`{47}`, 5–20/mm²) of smaller-to-medium pores with thin tight winged-aliform sheaths (`{82}`), very fine dense rays (`{115}`/`{116}`), and crisp thin continuous marginal parenchyma bands delineating growth increments.

## 3. Empirical Confirmation of Non-Trivial Visual Signal
In airgapped blind tests, `Claude Opus 5.6 (xhigh)` and `GPT-6.3 Astra (xhigh)` independently verified real anatomical resolvability far above chance (`12.5%`) and tabular ML (`7.1%–14.3%`):
- **Union species accuracy:** `8/14 (57.1%)` (`specimen_02, 03, 06, 07, 08, 09, 12, 14` solved across **6 distinct genera**), and **union genus accuracy `10/14 (71.4%)`** (both models also nailed genus *Afzelia* on `specimen_04` and `specimen_05`).
- Yet neither frontier model exceeds `50.0%` exact species accuracy (`reward = 0`), failing specifically on authentic congeneric *Afzelia* micro-anatomy and *Afzelia pachyloba* vs *Intsia bijuga* differentiation.

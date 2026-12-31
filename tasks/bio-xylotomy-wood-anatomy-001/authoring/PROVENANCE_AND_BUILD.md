# Provenance and Build Specification — `bio-xylotomy-wood-anatomy-001`

## 1. Source Dataset & Open License
- **Collection:** SmartWoodID — Smartwood Collection (Second Edition), Royal Museum for Central Africa (RMCA / AfricaMuseum), Tervuren, Belgium — Wood Biology Service (Tervuren Xylarium `Tw` physical wood vouchers).
- **IIIF Manifest:** `https://manifests.africamuseum.be/smartwood/Smartwood-prezi3-2025-03-11.json`
- **License:** Creative Commons Attribution 4.0 International (`CC-BY-4.0`).
- **Domain & Novelty:** `D03 Life Sciences & Agri-Food` / `I. Micro-Perception` (`multi_image`, `strict_zero_face`). First real-world forensic hardwood xylotomy (transverse end-grain wood anatomy) species-identification benchmark in VLE, targeting 8 visually overlapping lozenge-/winged-aliform tropical legume (*Fabaceae*) hardwoods including IUCN Vulnerable / CITES-protected *Afzelia* spp. and commercial look-alike genera (*Albizia*, *Berlinia*, *Gilbertiodendron*, *Intsia*, *Julbernardia*).

## 2. Single-Rig Physical Scale & Strict Voucher Disjointness
RMCA SmartWoodID contains two distinct imaging rigs identifiable by native scan height: a standard line-scanner (`1100 <= height <= 3200 px`) and a 2× higher-DPI macro flatbed rig (`height >= 5000 px`). To guarantee **100% identical physical micron-per-pixel optical magnification** across every image, all 22 vouchers in this task are strictly restricted to the standard line-scanner rig (`1144 <= height <= 2756 px`).

- **References (`8` distinct museum vouchers):** `Tw53917` (*Afzelia africana*, Gambia), `Tw2417` (*Afzelia bipindensis*, DRC), `Tw57069` (*Afzelia pachyloba*), `Tw724` (*Albizia ferruginea*, DRC), `Tw22674` (*Berlinia grandiflora*, Nigeria), `Tw332` (*Gilbertiodendron dewevrei*, DRC), `Tw22581` (*Intsia bijuga*, Madagascar), `Tw2285` (*Julbernardia seretii*, DRC).
- **Queries (`14` strictly disjoint museum vouchers, 0 overlap with references):**
  - `specimen_01`: `Tw1567` (*Afzelia bipindensis*, DRC)
  - `specimen_02`: `Tw1450` (*Albizia ferruginea*, DRC)
  - `specimen_03`: `Tw2018` (*Gilbertiodendron dewevrei*, DRC)
  - `specimen_04`: `Tw26431` (*Afzelia bipindensis*, Cameroon; cropped at `x=1200, y=1200` below a radial drying crack)
  - `specimen_05`: `Tw11081` (*Afzelia africana*)
  - `specimen_06`: `Tw11652` (*Intsia bijuga*)
  - `specimen_07`: `Tw2281` (*Julbernardia seretii*, DRC)
  - `specimen_08`: `Tw32753` (*Berlinia grandiflora*, DRC)
  - `specimen_09`: `Tw3958` (*Julbernardia seretii*, DRC)
  - `specimen_10`: `Tw51747` (*Afzelia pachyloba*, DRC)
  - `specimen_11`: `Tw11236` (*Afzelia bipindensis*)
  - `specimen_12`: `Tw8439` (*Berlinia grandiflora*, DRC)
  - `specimen_13`: `Tw22514` (*Intsia bijuga*, Malaysia)
  - `specimen_14`: `Tw47200` (*Afzelia africana*, Cameroon)
- **Non-uniform query class counts:** `{AFZELIA_BIPINDENSIS: 3, AFZELIA_AFRICANA: 2, BERLINIA_GRANDIFLORA: 2, INTSIA_BIJUGA: 2, JULBERNARDIA_SERETII: 2, AFZELIA_PACHYLOBA: 1, ALBIZIA_FERRUGINEA: 1, GILBERTIODENDRON_DEWEVREI: 1}`.

## 3. Deterministic Image Pipeline & Anti-Shortcut Hygiene
For every voucher, `authoring/build_and_audit.py`:
1. Fetches the native 1:1 pixel region (`1024×1024`, center crop except `Tw26431` at `(1200, 1200)` to exclude a radial drying crack) from the official RMCA IIIF endpoint (with exact center crop fallback if JP2 tile rounding returns >1024 px).
2. Converts to 8-bit grayscale (`L`) and applies identical per-image affine standardization (`mean = 128.0`, `std = 45.0`, clipped to `[0, 255]`) so wood-heartwood tint, staining, or illumination brightness cannot act as a non-anatomical shortcut.
3. Saves as lossless PNG (`optimize=True, compress_level=9`) and asserts that PNG chunks are strictly a subset of `{"IHDR", "IDAT", "IEND"}` (zero EXIF, tEXt, iTXt, or URL/voucher metadata).
4. Total asset footprint: **10.31 MiB** across all 22 PNGs (`<< 30 MiB` Git budget).
5. All 22/22 PNGs passed full-resolution visual inspection confirming zero cracks, zero black borders, zero scale bars, zero text overlays, and zero human faces.

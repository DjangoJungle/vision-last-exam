# Provenance & Curation Audit — `bio-diatom-nitzschia-001`

## Source Dataset
- **Dataset:** DIATLAS — The French freshwater DIatom ATLAS image dataset (Version v1, published July 2025)
- **Creators:** Corentin Galinier, Pauline Villefourceix-Gimenez, Clément Bojic, Carlos E. Wetzel, Jérémy Fix, Soizic Morin, and Martin Laviale (CNRS / Université de Lorraine, Laboratoire LIEC)
- **DOI:** `10.5281/zenodo.16260887` (`https://zenodo.org/records/16260887`)
- **License:** Creative Commons Attribution 4.0 International (`CC-BY-4.0`)

## Ground-Truth Objectivity & Nominate-Species Purity (`TASK_DESIGN.md §3.1`)
All images in DIATLAS were extracted directly from official French DREAL / DRIEE regional freshwater diatom taxonomic atlases authored by domain experts (Luc Ector, Carlos E. Wetzel, Marie-Yasmine Bey, Valérie Peeters, Asconit Consultants) for European Water Framework Directive (EN 14407) water-quality bio-monitoring, with Omnidia 2025 standardized species codes verified in `diatoms.csv` and `taxonomic_code.csv`.

Every single one of the **44 micrographs (`20` references + `24` blind queries)** has been verified against `diatoms.csv` to enforce **44/44 nominate-species purity (`official_taxon == omnidia_code == species_code`)**, with **zero infraspecific varieties** (e.g., no `NPAD` *N. palea var. debilis* or `NFIC` *N. filiformis var. conferta*). The `official_taxon` column in `authoring/split_manifest.csv` records this verification row-by-row for all 44 assets.

## Cross-Atlas Disjoint Split (`split_manifest.csv`)
To guarantee zero slide, plate, microscope-background, or PDF-source leakage between references and blind queries:
- **Reference exemplars (`20` images, 2 per species):** drawn exclusively from **Rhône-Alpes (`RA`, source IDs 7–12)** and **Île-de-France (`IDF`, source ID 5)**.
- **Blind query specimens (`24` images, unbalanced counts 1–4 per species):** drawn exclusively from **Loire-Bretagne (`LBG`, source ID 6)**, **Provence-Alpes-Côte d'Azur (`PACA`, source ID 1)**, and **Languedoc-Roussillon (`LAR`, source IDs 13–14)**.
- Every single specimen is documented row-by-row in `authoring/split_manifest.csv` with its exact `zenodo_path`, `source_id`, `page`, and `raw_scale_um_per_100px`.

## Physical Scale Calibration Verification
Per DIATLAS `README.pdf` (p. 4), the `scale` column in `diatoms.csv` specifies the real-world length in micrometers corresponding to `100 pixels` (`px_per_um = 100.0 / scale`). To eliminate PDF-scraping zoom outliers, curation strictly restricted all 44 specimens to standard 1500x regional atlas plates (`scale in [8.06, 8.70] um / 100 px`, native `11.5-12.4 px/um`) and verified that every valve's measured physical width and length fall within published Krammer & Lange-Bertalot / EN 14407 taxonomic ranges before Lanczos resampling (`0.96x-1.04x`) to an exact uniform `12.0 px/um` (`120 px = 10.0 um`). All 44 images were visually audited on a unified scale sheet to confirm full intact valves, zero debris occlusion, and zero embedded text or scale bars.

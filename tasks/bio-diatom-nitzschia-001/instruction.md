# Congeneric Freshwater Diatom (*Nitzschia*) Cross-Atlas Microscopy Taxonomy

You are provided with optical light-microscopy (bright-field and differential interference contrast) valve-view micrographs of **10 congeneric freshwater diatom species** within the genus *Nitzschia*, standardized from French regional river diatom atlases (EN 14407 water-quality bio-monitoring taxonomy) to an **exact uniform physical calibration of `12.0 pixels per micrometer` (`120 px = 10.0 µm`)**.

## Canonical Species Labels (10 Classes)

1. `nitzschia_amphibia` (*Nitzschia amphibia*)
2. `nitzschia_capitellata` (*Nitzschia capitellata*)
3. `nitzschia_dissipata` (*Nitzschia dissipata*)
4. `nitzschia_filiformis` (*Nitzschia filiformis*)
5. `nitzschia_fonticola` (*Nitzschia fonticola*)
6. `nitzschia_palea` (*Nitzschia palea*)
7. `nitzschia_paleacea` (*Nitzschia paleacea*)
8. `nitzschia_sociabilis` (*Nitzschia sociabilis*)
9. `nitzschia_soratensis` (*Nitzschia soratensis*)
10. `nitzschia_supralitorea` (*Nitzschia supralitorea*)

## Input Files

- `/workspace/references/<species>_ref1.png` and `/workspace/references/<species>_ref2.png` (**20 images total**): 2 verified reference exemplars per species sourced exclusively from two French regional river atlases (`RA` and `IDF`).
- `/workspace/specimens/specimen_01.png` ... `/workspace/specimens/specimen_24.png` (**24 images total**): 24 anonymized blind valve-view specimens sourced exclusively from **disjoint** French regional river atlases (`LBG`, `PACA`, and `LAR`) with differing bright-field/DIC contrast and natural intraspecific MacDonald-Pfitzer size variation.

**Important:** Species frequencies across the 24 blind specimens are **not uniform** (each species may appear anywhere from 0 to 5 times). Do not assume equal counts per species.

## Diagnostic Guidance

All 44 micrographs share an **exact physical scale of `12.0 px/µm` (`120 px = 10.0 µm`)**. Distinguish the 10 congeneric *Nitzschia* species using standard EN 14407 microscopic invariants rather than raw background brightness or valve length alone:

- **Fibulae (keel puncta) density & morphology:** number of fibulae per `10 µm` (`120 px`), dot-like vs. elongated bar-like fibulae, and **presence or absence of a widened central interspace (central nodule)** between the two median fibulae.
- **Keel/raphe eccentricity:** strictly marginal keel vs. visibly inset/subcentral keel (characteristic of *N. dissipata*).
- **Transapical striae visibility & density:** coarse punctate striae vs. fine resolvable striae vs. striae unresolved in standard light microscopy.
- **Valve outline, width, symmetry/sigmoid curvature, and apex morphology:** linear-lanceolate vs. elliptic-lanceolate, constricted mid-valve margins, subtle sigmoidicity, and cuneate, rostrate, subcapitate, or distinctly capitate apices.

## Output Specification

Write a valid UTF-8 JSON file to `/workspace/answer.json` with a single top-level key `"species_by_specimen"` mapping each exact specimen ID `"specimen_01"` through `"specimen_24"` to one of the 10 canonical species strings listed above.

Example format (fictional placeholder values):

```json
{
  "species_by_specimen": {
    "specimen_01": "nitzschia_palea",
    "specimen_02": "nitzschia_dissipata"
  }
}
```

## Scoring Rules

- **Strict binary reward (`{0, 1}`):** `reward = 1` if and only if all `24 / 24` blind specimens are classified to their exact ground-truth species with exact top-level and specimen key sets.
- Missing files, empty files, invalid JSON, duplicate keys, missing keys, unexpected extra keys, wrong value types, or invalid species labels receive `reward = 0`.

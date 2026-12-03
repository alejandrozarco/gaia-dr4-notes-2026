# Gaia DR4 notes, 2026

Status: comparisons of public catalogue and survey data, not peer reviewed. Date of this record: 2026-12-03 (UTC). Author: A. Zarco.

> [!IMPORTANT]
> **Produced by AI models** under the direction of the repository owner; not peer reviewed, and not checked by a
> professional astronomer. See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). The notes are meant for independent follow-up and are not
> discoveries; nothing here is confirmed and no priority is claimed. Credit for confirming, refining or refuting what a note
> describes belongs to whoever does that work. To refer to this record, please cite the archived repository: Zenodo,
> [doi:10.5281/zenodo.24787987](https://doi.org/10.5281/zenodo.24787987) (all versions; v0.1: [10.5281/zenodo.24787988](https://doi.org/10.5281/zenodo.24787988)).
> Questions, checks and corrections: [GitHub issues](https://github.com/alejandrozarco/gaia-dr4-notes-2026/issues).

This repository holds short notes on objects in the public Gaia DR4 tables (released 2026-12-02; ESA/Gaia/DPAC) that may
be worth a closer look by someone with the means to follow them up. Each note states what was compared, what was not
checked, and which earlier records were searched for. Earlier public records of the same objects are credited where they
were found.

## Notes

| # | object | note | open points | earlier public records found |
|---|---|---|---|---|
| 1 | Gaia DR4 1565090038328509696 | [a possible early-L companion of Alcor (80 UMa) at 33"](docs/1_Gaia_DR4_1565090038328509696.md) | no spectrum; no radial velocity; not shown to be bound | Gaia DR4's own ultracool-dwarf module lists the source as an ultracool-dwarf candidate; no record of it as a companion of Alcor was found in the sources searched (listed in the note) |

## Layout

- `docs/` : one page per note (the text of the record).
- `data/<Gaia DR4 source id>/` : the catalogue rows used and the derived tables, with a `README.md` describing each file.
- `scripts/<Gaia DR4 source id>/` : the scripts that produced the tables, with a `README.md`.
- `figures/` : figures referred to by the notes.
- `MANIFEST.sha256` : SHA-256 checksums of all files (`shasum -a 256 -c MANIFEST.sha256`).

## Data and reproduction

The tables are computed from public products: Gaia DR4 and DR3 (ESA Gaia Archive), the UKIRT Hemisphere Survey (WFCAM
Science Archive), Pan-STARRS1 DR2 (MAST), 2MASS (IRSA) and VizieR. The scripts are included as they were run, with local
folder names replaced by `work/` and the archive login helper replaced by an anonymous session (the Gaia DR4 tables used
here are served without a login). The scripts were written step by step during the work and are not a single pipeline;
`scripts/<id>/README.md` says which of them were re-run from this folder and reproduce the data files, and which need
downloads that are not included (survey images, model grids). Package versions are in `requirements.txt`.

## Licences and credit

Text, figures and derived tables: CC BY 4.0. Scripts: MIT. Rows copied from public archives remain under the terms of
their providers. See [`LICENSE`](LICENSE). Gaia DR4: Gaia Collaboration (2026), doi:10.57780/esa-da4c46f.
To refer to this material, see [`CITATION.cff`](CITATION.cff).

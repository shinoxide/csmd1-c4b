# Historical sources for the CSMD1–C4b study

This archive preserves all 117 Python files and three JSON selection files curated from the original study workflows. It retains separate copies for each run, even when their contents match. These files document the calculations behind the paper. For the tested numerical analyses, use the six scripts named `replay*.py` in the [companion repository](https://github.com/shinoxide/csmd1-c4b).

## Find the source of a result

Open `manifests/source_files.csv`. The `location` column distinguishes files in this ZIP from the 65 configurations retained in the repository. The `file` column is relative to the root of that location. The `source` column identifies the original research file. The two SHA-256 columns and `changes` distinguish the original bytes from the curated version. Changes include line-ending normalisation and removal of local paths or job labels.

| Under `workflows/reference/` | Scientific use |
| --- | --- |
| `fill_loops/modeller/` | C4b loop rebuilding |
| `haddock3_D1-D5/` | Sulfotyrosine treatment, topology checks and chain restoration |
| `reports/docking/` | Global screening, cross-engine comparison, regional recurrence, pose selection and SCR16–20 control |
| `MD_simulation/` | Physical checks, coordinate processing, contact and motion definitions, endpoint calculations and video sampling |
| `reports/md_preparation/` | C01 and C02 endpoint summaries and domain plots |
| `tmp/` | Recovered figure selections, views and plotting code, including Figure 2 v2 and revised Figures S6, S7 and S13 |

The accepted motion analyses are C01 version 1 and C02 version 2. Earlier plotting variants may differ from the published panel selection. Use the figure and table index in the dataset for the selected outputs.

## 17 December figure revision

The saved-frame plotter is `tmp/revision_pair_1217/Figure_S6_S7.py`. The seven-panel renderer is `tmp/c4b_structural_context/Figure_S13.py`. Paths here are relative to `workflows/reference/`. See the companion figure guide for dependencies and commands. The renderer uses the original projection and surface routines with the revised layout and numerical replay results. It needs the domain definitions in `reports/docking/`. Legacy scripts keep their original filenames, panel letters and earlier summaries for provenance. Only the current index defines the manuscript figures and tables.

## Execution and reuse

The Python sources have been checked for syntax. Some depend on the original research tree, application sessions, fonts, external software or modules outside this selection. Some execute at import, write files or launch other programs. The historical TYS patch can change an installed topology. Inspect these files as research records. The companion repository verifies their identities without running them.

The enclosed MIT licence applies to the authors’ software and documentation. Data, including structural derivatives and figure selections, retain their applicable terms. See the dataset’s `ATTRIBUTION.md`.

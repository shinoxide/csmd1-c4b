# Reproducing the figures and tables

Choose the relevant downloads from the [figure and table index](../manifests/figure_table_index.csv). Its `archives` and `members_or_pattern` columns list the data for each output, including the six videos. A vertical bar separates multiple sources. The [asset ledger](../manifests/asset_checksums.csv) lists the source and embedded SHA-256 hashes for the 17 December 2026 manuscript v3 and revised supplement. All six main-text images are resized. The 14 supplementary PNGs match their sources exactly and are available in `10_views.zip` under `figures/` with current filenames.

## Environment

The [compact example](../README.md#reproduce-selected-results) and offline tests use the Python 3.11+ standard library. The extended analysis uses NumPy. From the repository root in Bash, set up a virtual environment or use the supplied [Conda environment](../environment.yml).

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -m unittest discover -s tests -v
```

The tested versions are Python 3.12.14 and NumPy 2.3.5. Tests requiring the complete dataset run only when `CSMD_RECORD` points to the full record directory. The original modelling tools are described in the [scientific workflow](workflow.md).

## Numerical replay from six files

Set `record` to the folder containing the files below. Run these commands from the repository root. The four ZIPs total 333,361,386 bytes. No original research directory, trajectory downloads or MD software are needed.

- `06_docking_analysis.zip`
- `08_md_analysis.zip`
- `09_endpoints.zip`
- `10_source_data.zip`
- `file_manifest.csv`
- `SHA256SUMS`

```bash
record=.zenodo-staging/record  # Replace with your download directory
out=.zenodo-staging/replay
python3 scripts/verify_record.py "$record" --subset --extract "$out"
python3 scripts/replay.py --data "$out"
python3 scripts/replay_docking.py "$out" --examples "$out" --matrices
python3 scripts/replay_contacts.py "$out/motion" --csv "$out/occupancy.csv"
python3 scripts/replay_analysis.py "$out" --json "$out/summary.json" --s11 "$out/Table_S11.csv"
```

Choose a fresh `out` for each run. The extractor checks the repository’s archive hashes and the member index, then writes only the four analysis ZIPs. The JSON and CSV writers refuse to replace existing files. CSV input may include a UTF-8 byte-order mark. Read NPZs with `allow_pickle=False`.

### Docking and structural panels

For Figure 2 and Table 2, add `03_regional_E2_D6_s100917.zip` and `03_regional_E2_D4_s200917.zip` to the same folder. Run `python3 scripts/replay_poses.py "$record" --data "$out"`. This reads the original PDBs inside the ZIPs, recomputes non-cap contacts and measures all six labelled distances. Use `pose_lineage.csv` when comparing with chain-restored views. Figure 2 uses the revised v2 panels. The source table gives Å coordinates and six-decimal distances. Round once to two decimals.

For Figures 1 and S2–S4, extract the relevant input and context ZIPs separately. Filter `model_manifest.csv` on `illustration` to locate the selected alternatives. Use the exact run as well as the model number. The S3b comparison in `replay_docking.py` checks the rank, SCR26 pair count and terminal approach for emref_185 against the C02 interface and three-seed panel. Figure S4 uses the SCR16–20 boundary pair, neither of which entered MD.

Figure S1 and Tables 1, S1 and S4–S8 use model-level and comparison data. The matrix option recomputes all 4,346 cross-seed membership sets from the saved comparison arrays. `candidate_checks.json` gives independent SASA estimates. `candidate_prior_comparison.json` records compatible ClusPro comparisons for the selected models. `seed_panels.json` retains the three comparisons per candidate. The underlying withheld ClusPro coordinates prevent independent reconstruction of all cross-engine geometry.

### Trajectory figures

- **Figures 3 and S8.** Plot `production_time_ns` against `CSMD1_relative_MG15_BB_RMSD_first_nm`, `contact_pairs_4p5A` and `contact_retention_first_4p5A`. Use `total_loss_nm2` from the separate SASA table. For S8 use first-reference self and scaffold fits and `new_contact_pairs_vs_first_4p5A`.
- **Figure 4 and Tables S2 and S3.** `occupancy.csv` contains per-replica frequencies. For Figure 4, filter `occupancy.csv` to `window=full` and `recurrent_25=True`, then count distinct C4b–CSMD1 pairs within each pose across the three replica rows. Windows `full`, `first`, `second`, `pair` and `frame` represent the unscreened full trajectory, the halves, removal of flagged pairs and exclusion of flagged frames. Fractions are on a 0–1 scale. Pairs absent from every replica in a window have zero contacts. `summary.json` gives SCR shares in percent ordered first half, second half, full trajectory, image-observation counts by half and the C01 values for Table S11. Divide pooled SCR counts by pooled non-cap counts within a window.
- **Table S11.** `Table_S11.csv` reports the first-half, second-half and full SCR17 shares of pair observations. The final four fields report strict leads, percentage of all saved frames, tied maxima and denominator. In `domain_timeseries.csv` the comparison is `SCR17_pairs_4p5A > max(SCR18_pairs_4p5A, …, SCR21_pairs_4p5A)`. The script verifies per-frame totals against the non-cap motion series. Tied maxima count only towards the denominator.
- **Figure S5.** Use the temperature, pressure, density and potential arrays under `qc`. Each holds the mean, fifth percentile and 95th percentile, in that order. Plot `potential_difference` as second half minus first in kJ/mol. The final version uses the native 1 ps readings.
- **Figures S6 (C01) and S7 (C02).** Panels a–c show self-fit RMSD, centroid displacement and contact counts, respectively. Use `SCR*_CA_self_RMSD_first_nm` and `SCR*_CA_MG15_centroid_displacement_nm` from `motion_interface_timeseries.csv`. The similarly named self-fit field in `domain_timeseries.csv` has a different reference. Use the latter file for `SCR*_pairs_4p5A` and image markings. No temporal averaging is needed.
- **Figures S9 and S10.** Use `HB_NO_residue_pairs` and `salt_bridge_residue_pairs`, compare the three contact cutoffs and plot interpartner image counts on the full grid. In `summary.json` flag counts are interpartner image, cap and self-image, in that order. For endpoint sensitivity remove any snapshot with a cap or interpartner image flag.
- **Videos 1–6.** Read `videos/inputs/<replica>/frames.csv` alongside the corresponding MP4. The original render used PyMOL 3.1.0, the first frame’s secondary structure, a common camera and MG1–5 alignment. The last interval is 90 ps. The video index tests verify timing and membership. Visual rendering depends on the original software and assets.

### Endpoint panels

Figures 5 and S11 and Table S12 use native C01 `TOTAL` or C02 `total`. Match each 250 ps observation by replica, production index and time to the 4.5 Å counts. The replay checks all 4,800 joins. Compute a cumulative mean over observations in time order. Component fields `LJ` and `Coulomb` in C01 and `vdw_14` and `coulomb_14` in C02 include 1–4 terms. Use `electrostatic_plus_PB` or `coulomb_plus_PB` for the compensated term.

For Figure S12 the summary reports five lowest mean allocations per partner under each pose. Entries give the equal-replica mean, biological residue label and individual means. To reaggregate from per-snapshot allocations, add `09_decomposition.zip` and run the first command below. The optional second command also requires six `09_coordinates_*.zip` files and checks the dimensions and finite values of every coordinate array.

```bash
python3 scripts/replay_decomposition.py "$record"
python3 scripts/replay_decomposition.py "$record" --coordinates
```

C01 stores five terms per snapshot and residue in NPZ. C02 stores the corresponding terms in compressed CSV. Sum internal, van der Waals, Coulomb, polar and nonpolar contributions before averaging. The independent replay compares these to the archived full-window residue means. It does not run sander.

## Verification against the complete dataset

To check every ZIP and compare the numerical results with the reference values, use the full record folder. This also verifies the archived source code without executing it. The complete tests use temporary space for an independent extraction.

```bash
CSMD_RECORD="$record" python3 -m unittest discover -s tests -v
```

## Figure S13 coordinates and alignment

In addition to the two E2 pose ZIPs listed above, use `01_structures.zip`, `01_reference_context.zip`, `03_regional_E1_D4_s100917.zip` and `10_views.zip`. From the repository root with NumPy installed, choose a new output folder.

```bash
python3 scripts/replay_poses.py "$record" --data "$out" --s13 "$out/S13"
```

The calculation reads the original 5O32 structure and matrix, checks the US-align Cα order against the protein coordinates, and emits the transformed C3b and FI, the prepared C4b receptor, `aligned_pairs.csv` and `S13.json`. Angstrom coordinates are rounded only for PDB display. For each non-gap pair compute the Euclidean distance after applying `x @ rotation.T + translation` from `context/5O32_matrix.txt`. Take the square root of the mean squared distance over **all 1,494 pairs**, including the US-align dot positions. This gives 3.982714 Å. A calcium ion labelled CA at the end of the source alignment input is excluded from protein Cα atoms. The replay checks the C3b, C4b and FI cartoon coordinates.

To repeat the original fit with the study version of US-align (20261012), use the following commands in Bash. The archived text retains the alignment and omits local directory names. Compare the alignment strings, lengths, RMSD and matrix coefficients. A different software build may choose a different correspondence.

```bash
unzip -q "$record/10_views.zip" 'S13/*' -d "$out/views"
unzip -q "$record/01_reference_context.zip" 'context/5O32_matrix.txt' -d "$out/views"
(
  cd "$out/views/S13" || exit 1
  USalign 5O32_C3b_CA.pdb C4b_CA.pdb -m repeat_matrix.txt > repeat_alignment.txt
  diff -u ../context/5O32_matrix.txt repeat_matrix.txt
)
```

Panels a and b show C3 and resolved C2 footprints from 9QK2 and 9QJ5. Panel c shows FI proximity. Panels d and e compare C01 and C02 with those footprints. Panel f shows the C3b–C4b fit. Panel g uses the E1 pose from S3c. The [workflow](workflow.md#reference-footprints-and-factor-i-transfer) distinguishes the 5 Å footprint from the <2 Å clash count and explains the limits of these comparisons.

## Optional rendering

The numerical replay runs independently of `11_historical_sources.zip`. Its 117 Python files and three JSON selections include two portable plotters for the revised figures. The index columns `historical_archive` and `historical_members` identify supporting sources. Earlier filenames and panel letters in historical scripts document earlier outputs. Use the figure index for the accepted numbering.

After verifying the downloads, extract the historical ZIP to a new directory. The commands below use the numerical replay, the extracted views above and a fresh copy of the rendering files. Use only the named plotters. Other historical scripts can launch external programs or write into the original research layout.

```bash
unzip -q "$record/11_historical_sources.zip" -d "$out/plot"
art="$out/plot/workflows/reference/tmp"
python3 "$art/revision_pair_1217/Figure_S6_S7.py" "$out/motion" "$out/domains"
cp "$out/views/S13/"*.npz "$art/c4b_structural_context/"
export CSMD_FONT_DIR=/mnt/c/Windows/Fonts
python3 "$art/c4b_structural_context/Figure_S13.py" "$out/S13/S13.json"
```

- **S6 and S7.** Use NumPy and Matplotlib. The validated plotting environment used NumPy 1.26.4 and Matplotlib 3.10.1. Each figure begins at panel a. The C02 header in the submitted artwork was relabelled separately. Font and rasterisation differences can change PNG hashes. The exact originals are in `10_views.zip`.
- **S13.** The renderer uses NumPy, Pillow, ReportLab, Poppler `pdftoppm` and locally available Arial files `arial.ttf` and `arialbd.ttf`. Adjust `CSMD_FONT_DIR` for your system. The figure PDF and 600 dpi PNG are written beside the renderer. The supplied ChimeraX meshes preserve the projections used for this figure. The original mesh routines are `mesh.py` and `revision_pair_1217/ribbon.py`. Regenerating the fit and clash counts requires no graphics software.

For the other figures, paths below are relative to `workflows/reference/tmp/` inside the historical archive. The analysis scripts recreate numerical results. Exact reconstruction of older layouts may require application sessions, fonts or manual compositing.

| Output | Historical implementation or inputs |
| --- | --- |
| 1, 2 | `CSMD1_figure1_renumber/render.py`, `fig2_v2_dec15/` and the 10_views projection matrices |
| 3, 4, S4 | `results_replies_1212/` with earlier plotting support |
| 5, S11 | `CSMD1_results_20261211_savedframes/plots.py` and `CSMD1_results_20261208_revision/charts.py` |
| S1–S3, S5 | `CSMD1_docking_figure_update/`, `CSMD1_results_20261208_revision/` and selected molecular views |
| S8–S10 | `CSMD1_results_20261211_supplement/plots.py`, alignment, polar contact and image panels |
| S12 | `CSMD1_results_20261206_26976a34/plots.py`, historically labelled FigS7 |

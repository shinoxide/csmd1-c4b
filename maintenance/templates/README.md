# Docking models and molecular dynamics analyses of human C4b with CSMD1 fragments

This single dataset connects docking hypotheses to measured trajectories and endpoint calculations for two human C4b–CSMD1 complexes. The coordinates describe fragments in a modelled system. Both starting poses were selected under the same MG5 restraints. Differences between poses cannot establish full-length binding stoichiometry, affinity, competition or factor I activity.

**Local candidate for review.** The approved code revision, dataset version, paper and identifiers remain unassigned. The companion repository is [csmd1-c4b](https://github.com/shinoxide/csmd1-c4b). Consult ATTRIBUTION.md before reuse.

{{TRAJECTORIES}}

## Choose a download

| Files | Contents |
| --- | --- |
| 01_structures, 01_reference_context | C4b rebuilding, AlphaFold DB sources, capped inputs, residue maps, restraints, context structures, transfer matrices, domain selections |
| 02_global_D1 through D6 | 5,850 global HADDOCK3 final models including unclustered output. Retain inner gzip files until needed. |
| 03_regional_* | 4,346 final models in 11 completed searches. E1 D6 seed 100917 stopped during flexible refinement. |
| 04_boundary_SCR16-20_F12 | 197 final models with SCR17 internal |
| 06_docking_analysis | Per-model contacts, scores, flags, qualifying global pairs, matrices and regional panels |
| 07_md_setups, 07_protein_references | Starting coordinates, index groups, original stage settings, atom identities, selection indices, first and last frames, shared minimised references and box audit |
| 08_md_analysis | Physical QC, preprocessing audits, fitted transforms, motion, contacts, windows and events |
| 09_endpoints, 09_decomposition | Native scores and summaries, input controls, residue-level allocations |
| 09_coordinates_* | Six independent ZIPs of 800 protein snapshots each. Each NPZ stores coordinates_A and physical_box_A in Å. |
| 10_source_data, 10_views, 10_videos | Matched examples, footprint and FI data, revised supplementary PNGs, US-align inputs and correspondence, rendering meshes and six MP4s with frame maps |
| 11_historical_sources | Curated study implementations, figure selections, provenance ledger and software licence |

Stage 05 is reserved for the 632 ClusPro centres. Their coordinate files are withheld. Cite the archived screen summaries as derived analyses. Do not infer an exhaustive negative result from an incomplete search or an unresolved structure.

The six replay scripts in the companion repository work without the historical source ZIP. That archive preserves the earlier analysis and rendering code for inspection.

## Inspect and verify

Each ZIP is a separate download. From a directory containing the complete record, run `sha256sum -c SHA256SUMS` in Bash. For individual downloads, compare `sha256sum filename.zip` with the corresponding checksum line. The list covers every other record file. The code repository independently records the reviewed ZIP hashes in `manifests/archive_checksums.csv`.

For the numerical replay, download `06_docking_analysis.zip`, `08_md_analysis.zip`, `09_endpoints.zip`, `10_source_data.zip`, `file_manifest.csv` and `SHA256SUMS`. Set `record` to that directory. Run these commands from the companion repository root with Python 3.11+ and NumPy installed. Choose a new output directory.

```bash
out=.zenodo-staging/replay
python3 scripts/verify_record.py "$record" --subset --extract "$out"
python3 scripts/replay.py --data "$out"
python3 scripts/replay_docking.py "$out" --examples "$out" --matrices
python3 scripts/replay_contacts.py "$out/motion"
python3 scripts/replay_analysis.py "$out" --json "$out/summary.json" --s11 "$out/Table_S11.csv"
```

Add `03_regional_E2_D6_s100917.zip` and `03_regional_E2_D4_s200917.zip` to check the selected PDBs directly with `python3 scripts/replay_poses.py "$record" --data "$out"`. C01 is emref_295 and C02 is emref_393. Raw segment A contains C4b and B contains CSMD1. Display chains A/B/C and X retain biological numbering.

Table S11 counts saved frames with more non-cap 4.5 Å pairs for SCR17 than for any other repeat. Ties remain in the denominator. Older grouped exports in the original analysis record are retained only as provenance.

The 17 December revision separates C01 (Figure S6) and C02 (Figure S7), both with panels a–c. Figures S8–S12 cover alignment, polar contacts, image sensitivity, endpoint trajectories and decomposition. Figure S13f shows the 5O32 superposition and S13g the E1 overlap with transferred FI. For the structural replay add `01_structures.zip`, `01_reference_context.zip`, `03_regional_E1_D4_s100917.zip` and `10_views.zip` to the two selected pose archives. Run `python3 scripts/replay_poses.py "$record" --s13 "$out/S13"`. See the companion figure guide for the optional rendering commands.

## Indexes and conventions

- `file_manifest.csv` lists one row per ZIP member. The key is archive plus member. Bytes and SHA-256 refer to the unzipped member, retaining any inner compression. Source is a relative identifier for an original file, a curated historical copy or a generated member. It is provided for provenance. The record has its own relative paths.
- `model_manifest.csv` covers all 11,025 distinct original file hashes. The selection_note field records why C02 was prioritised over S3b. Filter illustration for C01, C02, S3a–c or S4_113 and S4_136. Blank archive and member fields identify withheld coordinates. ClusPro ranks are computed within run and mode by descending membership, with tied ranks. Raw cluster labels are preserved. Scores are engine-specific.
- `snapshot_index.csv` joins replica and zero-based production_index to source_index in the longer saved stream, absolute_ps, production_time_ns, ZIP member, hash and evaluation provenance. C01 reused 400 calculations per replica. C02 reused 20 throughput evaluations per replica. The remaining 400 and 780 are the respective parallel800 contributions.
- `trajectory_inventory.csv` describes the six approved coordinate files. Use record_file and status for availability. Fields source_member and member describe transfer layout. The earlier inventory inside 10_source_data documents the plan at curation time. `excluded_topologies.csv` records identities only.
- `figure_table_index.csv` maps the paper to ZIPs, member patterns and calculations. A vertical bar separates multiple sources. The optional historical_archive and historical_members columns point to supporting original implementations. `asset_checksums.csv` records separate source and embedded hashes for the 20 images. The six main text images are resized. The 14 supplement PNGs in `10_views.zip` match the revised document exactly. Manuscript files and raw authoring sessions are excluded.

Three independent 200 ns replicas per pose yield 20,000 frames each, saved every 10 ps from 0.005 to 199.995 ns. Production time is (saved time in ps − 2375)/1000. Use each replica’s first saved frame for RMSD and starting contacts. Use the shared minimised structure for SCR centroid displacement after MG1–5 alignment. Motion uses nm, docking uses Å and endpoint energies use kcal/mol. Physical QC potential is in kJ/mol. Contact events use minimum-image non-cap heavy atoms at 0.45 nm with 0.40 and 0.50 nm sensitivity checks. SASA loss includes caps and uses 2,000 samples per replica at 100 ps. The 800 endpoint scores per replica are sampled at 250 ps. Treat replicas as the independent units.

The processed protein-only XTC selection preserves partner tracking and the periodic box. It excludes solvent and ions. Pair it with the corresponding first_production.pdb and pose-specific atoms.csv in 07_protein_references. Full-system trajectories, energy binaries, parameter-bearing topologies, checkpoints and engine scratch files are excluded. Recomputing full-system preprocessing, energies and physical QC from raw runs requires additional inputs. QC tables support reanalysis of recorded values. Trajectory movies are sampled illustrations. See the repository workflow for the exact scope.

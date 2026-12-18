# How the study was assembled

The analysis uses the accepted docking and simulation outputs. The [source ledger](../manifests/source_files.csv) lists 185 files with their original identifiers, SHA-256 hashes and recorded edits. The `location` column points to either the [65 configurations](../configs/) in Git or the optional `11_historical_sources.zip` in the study dataset. Read `file` relative to that location.

The [six analysis scripts and two verification tools](../scripts/) operate on saved results. The historical archive preserves the 117 Python files and three JSON selections under `workflows/reference/`. These files document production methods and rendering, including version-specific dependencies. Some write files or call external programs. The scripts in Git can reproduce selected numerical results without executing the historical code.

## From structures to docking

C4b came from PDB 5JTW. Chains A (β, 20–675), B (α′, 757–1427) and C (γ, 1454–1744) retain precursor numbering (P0C0L4). Alternate conformers, terminal OXT, hydrogens and heteroatoms were removed before rebuilding. MODELLER 10.8 rebuilt A671–675, B1231–1255, B1414–1427 and C1454–1463 with one available flanking residue per boundary. Seed −24680 yielded one base model and 20 loop refinements. Two passed the geometry checks. BL0004 was chosen after inspecting packing. See `rebuilding/` in 01_structures and `fill_loops/modeller/c4b_fill.py` in the historical archive under `workflows/reference/`.

Maestro preparation included TYS at B1417, B1420 and B1422, protonation and restrained minimisation. Human CSMD1 (Q96PZ7) fragments from overlapping AlphaFold DB v6 predictions received acetyl and N-methylamide caps. Alternative predictions share sequence and structural information. Interdomain uncertainty, omitted glycans, the rest of the ectodomain and membrane anchoring limit the interpretation.

| Input | SCRs | Q96PZ7 | Source | HADDOCK3 | ClusPro |
| --- | --- | --- | --- | ---: | ---: |
| D1 | 17–21 | 2620–2914 | F10 | 975 | 100 |
| D2 | 17–21 | 2620–2914 | F11 | 980 | 113 |
| D3 | 23–26 | 2976–3210 | F11 | 968 | 110 |
| D4 | 23–26 | 2976–3210 | F12 | 986 | 101 |
| D5 | 17–21 | 2620–2914 | F9 | 969 | 110 |
| D6 | 17–21 | 2620–2914 | F12 | 972 | 98 |

HADDOCK3 2026.8.0 used neutral C4b termini, a single C4b segment A with native backbone breaks, CSMD1 segment B and a local correction to give −1 e per TYS. The historical charge patch edits installed topology files. Inspect it as provenance only. The patch and the CHARMM partial charges serve different force-field conventions. ClusPro did not support sulfotyrosine. For this search only, the three sites were represented as TYR by removing the sulfate atoms S, O1S, O2S and O3S. All remaining heavy-atom coordinates at these sites match the prepared receptor. The HADDOCK3, MD and MM/PBSA models retain TYS. Compare ClusPro cluster sizes within input and scoring mode. Preserve the supplied cluster label and compare scores only within a protocol.

Each global HADDOCK3 run used seed 917 and 50,000 rigid-body poses with random ambiguous restraints. The best 1,000 proceeded to refinement. Six intrareceptor Cα restraints maintained chain assembly. Automatic contact restraints were enabled during flexible refinement and minimisation for global and boundary runs. FCC clustering used a 0.60 threshold with a minimum size of four. Include unclustered models. The historical folder name ending in D1-D5 also contains D6. The analysis distinguishes configured seeds from per-model randomisation.

### Global agreement and screens

Define a docking contact as a distinct non-cap residue pair with at least one heavy-atom separation ≤5 Å. Fit 1,564 C4b scaffold Cα atoms outside the rebuilt intervals. Compare only identical SCR constructs. Use the union of contacting CSMD1 residues for local RMSD. A match requires ≥10 shared pairs, Jaccard ≥0.20 and either local RMSD ≤6 Å or whole-fragment RMSD ≤10 Å. Count the union once. The archived comparison summaries cover 616,152 same-input pairs and 2,052,510 compatible pairs. The replay verifies the supplied qualifying list and summary totals. Reconstructing the entire search over centre coordinates requires the withheld files.

Apply the global context gates in order to the best 100 HADDOCK3 models per input and all ClusPro centres. The gates test geometry and completeness, rebuilt-region contact, overlap with fixed flanking residues, glycan attachment proxies, overlap with transferred factor I (FI) and mean contacting-residue pLDDT ≥70. For HADDOCK3, also require zero cap contacts at the second gate. The neighbouring segment test fits up to 60 flanking residues on either side and flags atom pairs below 2 Å. The glycan proxy requires ≥8 Å from the opposite partner to the selected Asn ND2 atoms, including C4b 226, 862, 1328 and 1391 and CSMD1 sequons. These tests cannot demonstrate glycan accommodation. The binary screen omits FI. The full screen includes it.

| Input pool | Geometry | Rebuilt/cap | Neighbours | Glycan | FI | Confidence |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HADDOCK3, 600 | 600 | 413 | 255 | 111 | 69 | 58 |
| ClusPro, 632 | 632 | 281 | 92 | 26 | 7 | 6 |

The SCR16–20 F12 boundary control (2555–2856) used seed 917 with 2,000 initial poses and 200 selected for refinement. SCR17 was internal. Among 197 final models, 102 contacted SCR17. This changes both fragment boundaries. Only models 113 and 136 matched one another under the within-run criteria.

### Regional selection and reference complexes

E1 tested CUB-side Lys1340, Lys1375 and Lys1379. Lys1369 was withheld near a glycan site. E2 used Val516, Phe532 and Asp534 in MG5, informed by global docking. Regulator context used C3b complexes 2WII, 5FO8 and 5FO9. US-align matrices and nearest-residue mappings are in 01_reference_context. FI placement came from 5O32.

Each active residue had an ambiguous restraint to accessible non-cap residues of D6 (221 passive residues) or D4 (162). Target 2 Å with lower and upper deviations of 2 and 0 Å, respectively. Random removal used two partitions. Global random restraints and automatic contact restraints were disabled in these regional runs. Each arm used seeds 100917, 200917 and 300917, each selecting 400 of 10,000 poses. E1 D6 seed 100917 stopped during flexible refinement. Pilot refinements are excluded.

| Arm | Completed seeds | Final | Recurrent | Full screen | Both |
| --- | ---: | ---: | ---: | ---: | ---: |
| E1 D6 | 2 | 774 | 433 | 37 | 0 |
| E1 D4 | 3 | 1,177 | 354 | 39 | 0 |
| E2 D6 | 3 | 1,196 | 1,076 | 365 | 359 |
| E2 D4 | 3 | 1,199 | 1,103 | 263 | 260 |

Regional recurrence requires a qualifying **local** match in every other completed seed of that arm. Matching partners need not themselves clear the screens. A mutually matching panel requires all pairwise comparisons. Regional screens excluded cap contacts and recorded rebuilt contacts separately. Selection used recurrence, full clearance, support across seeds, interface confidence and proximity to fragment termini. Only C01 (E2 D6 seed 100917 model 295) and C02 (E2 D4 seed 200917 model 393) entered MD. Their shared MG5 placement is conditional on the common E2 restraints.

**Why C02 was selected (Figure S3b).** In E2_D4_s200917, emref_185 ranked first. SCR26 accounted for 55 of 58 non-cap pairs and residue 3210 at the artificial C terminus came within 3.40 Å of C4b. All 61 pairs in emref_393 (C02) involved internal repeats SCR24 (22) and SCR25 (39). Models 30, 393 and 314 from seeds 100917, 200917 and 300917, respectively, passed the full screen and matched each other. Selecting C02 limited sensitivity to the fragment boundary. The `selection_note` field in `model_manifest.csv` records this decision. The original ranks are unchanged.

### Reference footprints and factor I transfer

For Figure S13a–e, use the 5 Å heavy-atom criterion and C4b precursor numbering. C01 shared 7 of its 25 contacting C4b residues with the substrate C3 footprint in 9QK2. C02 shared 14 of 27. Neither overlapped the resolved C2 footprint in 9QJ5 (0/25 and 0/27). The C2 protease domain was unresolved. The MG5-directed restraints influenced the overlap. These comparisons suggest hypotheses about substrate recognition and cannot establish competition.

For S13f, US-align superposed C3b chains A and B of 5O32 on prepared C4b. The original transformation gives a global RMSD of 3.98 Å over 1,494 aligned Cα pairs. The fit used the complete gapped alignment. The shorter residue mapping for regulator contacts serves a different purpose. In the Cα-only alignment files all chains share the label A and TYS uses its parent TYR name. The coordinates are unchanged.

Apply that same transformation to factor I (FI, chains D and I). Its modelled position places 34 C4b residues within 5 Å and also creates clashes with C4b. For the separate FI–CSMD1 screen, fit each docking receptor to the 1,564-residue C4b scaffold and count heavy-atom pairs strictly below 2 Å. The E1 example in S3c and S13g has 286 such pairs. C01 and C02 have zero. This screen depends on the assumed FI placement. It cannot establish FI activity or exclude other binding geometries.

## From poses to trajectories

Use `pose_lineage.csv` for the original PDB, chain-restored display copy and MD-prepared structure hashes. Display copies preserve the selected coordinates and restore C4b A/B/C and CSMD1 X. Maestro restored charged receptor termini. CHARMM-GUI supplied CHARMM36m, modified TIP3P, nominal 0.15 M NaCl and ACE/CT3 caps. C01 and C02 contained 20 and 18 disulfides. TYS terminal sulfate oxygens, sulfur and bridging oxygen carried −0.525, +0.970 and −0.400 e, with net −1 e per TYS. The coordinate-only inputs and group indices in 07_md_setups do not contain the complete force field.

Minimisation used restrained and free stages with maximum force thresholds of 1,000 and 500 kJ mol⁻¹ nm⁻¹. The two `.mdp.in` files are templates. For each pose the three replicas shared a minimised structure. NVT velocity seeds were 104729, 130363, 155921 (C01) and 196613, 224737, 262147 (C02). Apply the five equilibration stages in this order.

| Stage | ps | Backbone / side-chain restraints (kJ mol⁻¹ nm⁻²) |
| --- | ---: | --- |
| nvt | 125 | 400 / 40 |
| npt_strong | 250 | 400 / 40 |
| npt_mid | 500 | 100 / 10 |
| npt_low | 500 | 10 / 1 |
| npt_free | 1,000 | 0 / 0 |

**Table S10 settings.** The PME grid spacing was 0.12 nm with fourth-order interpolation and relative tolerance 10⁻⁵. The Verlet inputs used a 1.2 nm list cutoff, updates every 20 steps and buffer tolerance 0.005 kJ mol⁻¹ ps⁻¹ per particle. No analytical dispersion correction was applied. LINCS constrained bonds involving hydrogen with order 4 and one iteration. Temperature and pressure coupling times were 1 and 5 ps, respectively, with compressibility 4.5 × 10⁻⁵ bar⁻¹. The original MDPs leave some defaults implicit.

**Equilibration criteria.** For the system, solute and solvent separately, each stage required a second-half mean temperature within 5 K of 310.15 K and a difference of at most 5 K between the last two quarter means. In stage 5, the final two quarter means of density, volume and potential energy each had to agree within 1% of the absolute second-half mean. Second-half pressure had to average within 100 bar of 1 bar. The minimum protein–image separation across all saved stage 5 frames had to be at least 2.4 nm. These are equilibration gates. Production image flags are analysed separately.

GROMACS 2025.4 used 2 fs steps, PME, a 1.0–1.2 nm force switch, velocity rescaling at 310.15 K and isotropic C-rescale at 1 bar for NPT. The production files preserve the original **25 ns** settings (12,500,000 steps). The 100 and 200 ns windows continue the same trajectories. Each `verification/<replica>/active_tpr_decoded.json` in 08_md_analysis records **100,000,000** steps in the final active input. The retained restraint definition has zero active A-state force constants. Free energy was disabled. Inactive B-state values exert no production restraint. The initial equilibration gates and subsequent production QC answer different questions.

| Observable | Samples per replica | Grid and reference |
| --- | ---: | --- |
| Physical QC | 200,001 | 1 ps including both endpoints. Closed halves share 100 ns. |
| Motion and interface | 20,000 | 10 ps, 0.005–199.995 ns. Two nonoverlapping 10,000-frame halves. |
| Total SASA loss | 2,000 | 100 ps starting at production index 0. Includes caps, TYS and both partners’ surface loss. |
| MM/PBSA | 800 | Every 25th frame, 0.005–199.755 ns. Each half contains 400 evaluations. |
| Movie | 2,001 | Every tenth coordinate frame plus index 19,999. |

Production index `i` maps to source frame `i + 225` and absolute time `2380 + 10i` ps. Subtract 2,375 ps before converting to production ns. The approved XTCs are continuously tracked, reconstructed protein partners with periodic boxes, no rotational fit, 0.0001 nm precision and no explicit solvent or ions. Fit MG1–5 (544 Cα atoms, residues 20–563) or the 1,564-atom scaffold. RMSD and contact retention use the first saved frame of each replica. SCR displacement compares Cα centroids with the common minimised structure after MG1–5 alignment. Internal motions use independent fits.

MDAnalysis 2.10.0 measured non-cap heavy-atom residue-pair contacts under the minimum-image convention. The primary cutoff is 0.45 nm, with 0.40 and 0.50 nm sensitivity checks. Hydrogen bonds use donor–acceptor ≤0.30 nm and donor–H–acceptor ≥150°. Salt bridges use ≤0.40 nm. SASA uses a 0.14 nm probe, 960 points per heavy atom and the tracked assembly without reimaging. Total loss equals the sum of isolated partner areas less the complex area. The docking one-face convention divides the loss by two.

For Table S11, sum SCR17 pairs and divide by all non-cap pairs separately for each 100 ns half and for the full trajectory. Within each C01 frame, compare the SCR17 count with the largest of SCR18 through SCR21. Only a strict lead counts towards dominance. Retain ties in the 20,000-frame denominator. The two `configs/analysis/*_methods.json` files and older summary exports in archive 08 document the original processing. Their grouping fields are historical and are unused in the manuscript analyses.

For recurrence, require occupancy ≥25% or ≥50% in **every** replica in the same window. The pair screen removes individual image-flagged observations, including dual direct/image events, while keeping all 20,000 frames. The frame screen excludes the union of cap and interpartner image frames. Denominators are 19,300 / 20,000 / 19,627 for C01 and 17,080 / 14,011 / 20,000 for C02. Self-image proximity is a separate 100 ps diagnostic. Use C01 motion 01 (21 November) and C02 motion **02** (4 December), which supersedes the unsuccessful C02 first analysis.

## Endpoint estimates

The 1 December C01 and 5 December C02 reviews define the accepted parallel800 series. Input preparation used gmx_MMPBSA 1.6.5 and ParmEd 4.3.1. The Amber 22 sander engine in AmberTools 23.3 evaluated the complex and separated partners using identical component coordinates. The linear PB model used dielectric constants 1 and 80, 150 mM ionic strength, 310.15 K and provisional TYS sulfur/oxygen radii of 2.3/1.8 Å. Nonpolar allocations were reconstructed from atomic surface areas. Keep the native total distinct from rounded allocations. Solute entropy was omitted.

C01 reused the first 400 evaluations per replica. C02 combined 780 new evaluations and 20 throughput checkpoints per replica. Join by replica and production index, never by concatenating job folders. Compute means within each replica, then the arithmetic mean and sample standard deviation across three replica means. The time series are correlated. The endpoint estimates describe these two starting poses and cannot establish binding affinity or a thermodynamic ranking.

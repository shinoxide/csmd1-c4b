# How two CSMD1 fragments contact human C4b

We compared CSMD1 short consensus repeats (SCRs) 17–21 and 23–26 by docking each fragment to C4b and running three independent 200 ns molecular dynamics (MD) simulations per selected pose.

Both poses came from regional docking runs targeting the same three residues in C4b domain MG5. The poses shared 15 of 37 contacting C4b residues. More contacts recurred across all three simulations of SCR23–26.

| Pose | CSMD1 fragment | Docked residue pairs | Recurring pairs in MD |
| --- | --- | ---: | ---: |
| C01 | SCR17–21 | 48 | 2 |
| C02 | SCR23–26 | 61 | 20 |

Docked pairs had heavy atoms within 5 Å. Recurring pairs were within 4.5 Å for at least 25% of frames in each replica. These counts describe the modelled interfaces and cannot establish relative binding affinity.

## Reproduce selected results

With Python 3.11 or later, run the bundled example from the repository root. It checks docking contacts, six atom distances and MM/PBSA estimates without downloads.

```bash
python3 scripts/replay.py
```

The [figure guide](docs/figures.md) covers contact recurrence, frame-level SCR17 dominance (Table S11) and factor I transfer (Figure S13). The Zenodo dataset is in preparation.

[Methods](docs/workflow.md) · [Figure and table index](manifests/figure_table_index.csv) · [Software licence](LICENSE) · [Data reuse](maintenance/templates/ATTRIBUTION.md)

# Dataset maintenance

These tools assemble and audit the study dataset from the authors’ source files. They are separate from the [reader analyses](../docs/figures.md), which use the downloadable archives.

The builders cover docking models, measurements, endpoint coordinates, structural references and historical sources. Their default mode previews the selection. The transfer helper runs offline unless explicitly called with `--fetch`. The record assembler updates local manifests and checksums. No tool publishes data.

The [source ledger](../manifests/source_files.csv) records which inputs remain in Git and which are stored in `11_historical_sources.zip`. The [archive checksums](../manifests/archive_checksums.csv) identify all reviewed ZIPs.

# LipidExplorer Benchmark & Evaluation Dataset Index

This directory provides the benchmark evaluation dataset, stratified JSON sample sets across quality grades, representative raw spectra across mass accuracy domains, and the complete 150,000-record metadata index with full LC-MS/MS run traceability.

---

## 1. Directory Structure

```text
benchmark_data/
├── metadata_audit_summary.json        # Comprehensive quality & statistics audit for the 150k dataset
├── metadata_index_150k.parquet        # Complete 150,000-record metadata index (fast query)
├── metadata_index_150k.tsv.gz         # Gzipped TSV metadata index (text/universal format)
├── samples/                           # Stratified samples (2,000 files total, 500 per grade)
│   ├── samples_manifest.json          # Index linking filename, grade, score, lipid name & RT
│   ├── grade_A/                       # 500 Grade A experimental JSONs (Highest confidence)
│   ├── grade_B/                       # 500 Grade B experimental JSONs
│   ├── grade_C/                       # 500 Grade C experimental JSONs
│   └── grade_D/                       # 500 Grade D experimental JSONs
└── spectra_by_resolution/             # Raw spectra from distinct mass accuracy domains
    ├── high_resolution_orbitrap/      # 50 spectra (Orbitrap Exploris, Q Exactive HF, sub-5 ppm)
    └── unit_resolution_qqq_qtrap/     # 50 spectra (Waters Xevo TQ-XS, Sciex 6500+ QTrap, nominal mass)
```

---

## 2. Deliverables Summary

### (1) 150,000-Record Metadata Index Table & Audit Summary
- **Audit File**: `metadata_audit_summary.json` provides an aggregate quality audit across all 150k entries:
  - **Dataset Sources**: MoNA (67,830), LipidSearch (44,948), MS2Lipid (35,779), lipidmaps (1,443).
  - **Missing Rates**: RT (0.0%), Polarity (0.0%), Adduct (12.47%), CE (92.08% — unpopulated in public batch runs, explicitly given in dedicated challenge subsets).
  - **Lipid Categories**: 78 unique classes (TG: 44,228, PC: 19,963, FA: 10,103, PE: 9,800, etc.) and 222 subclasses.
  - **Uniqueness**: 150,000 unique spectrum UIDs, 126,399 unique exact spectrum hashes, 60,256 unique annotated lipid species.
  - **Cross-Source Overlap**: Independent acquisitions retain 0 raw bitwise exact hash overlap, with 751 shared molecular species between LipidSearch and MS2Lipid.
- **Index Files**: `metadata_index_150k.parquet` (14 MB) and `metadata_index_150k.tsv.gz` (9 MB).
- **Contents**: 150,000 records, comprising all 82,170 real experimental runs (`LipidSearch`, `MS2Lipid`, `lipidmaps`) and 67,830 evaluation benchmark spectra.
- **Traceability Fields**:
  - `spectrum_uid`: Unique spectrum identifier.
  - `source_dataset`: Source pipeline/origin (`LipidSearch`, `MS2Lipid`, `lipidmaps`, `evaluation_benchmark`).
  - `source_file`: Original raw LC-MS/MS data run filename (e.g., `108_630_start_211__PC(35:1)+HCOO.json`).
  - `instrument`: Mass spectrometer platform (e.g., *Thermo Scientific Orbitrap Exploris 240*, *Q Exactive HF*, *Waters Xevo TQ-XS*, *Sciex 6500+ QTrap*).
  - `resolution`: Mass resolution regime (`high_resolution_supported`, `low_resolution_supported`, `unknown`).
  - `collision_energy`: Collision energy (CE in eV or normalized, e.g., `30.0`, `-18.0`).
  - `precursor_mz` & `rt_raw_json`: Exact precursor $m/z$ and retention time (minutes).
  - `lipid_id`: True lipid identity and adduct form.
  - `polarity`: Ionization polarity (`1` for positive, `-1` for negative).
  - `method_parameters`: Product mass tolerance (ppm) and top-N filtering settings.

### (2) Stratified Quality Grade JSON Samples
- **Count**: Exactly 500 JSON files per grade (2,000 files total).
  - **Grade A** (`samples/grade_A/`): Highest annotation confidence, multi-fragment structural confirmation.
  - **Grade B** (`samples/grade_B/`): High-confidence identification with minor missing diagnostic fragments.
  - **Grade C** (`samples/grade_C/`): Moderate confidence, class-level or headgroup-only confirmation.
  - **Grade D** (`samples/grade_D/`): Lower confidence, weak signal or noisy background.
- **Manifest**: `samples/samples_manifest.json` provides an instant lookup table of all 2,000 samples.

### (3) Multi-Domain Raw Spectra
Representative raw spectra with complete peak lists `[m/z, intensity]` extracted from both high-resolution and low-resolution instruments:
- `high_resolution_orbitrap/`: Accurate mass spectra ($\le 5\text{ ppm}$ tolerance) from Thermo Orbitrap Exploris 240, Q Exactive HF, and Tribrid instruments.
- `unit_resolution_qqq_qtrap/`: Nominal mass spectra ($0.5\text{ Da}$ / $500\text{ ppm}$ tolerance) from Waters Xevo TQ-XS and Sciex 6500+ Triple Quad / QTrap instruments.

---

## 3. Python Quick Start

### Querying the Metadata Index
```python
import pandas as pd

# Read parquet index
df = pd.read_parquet("benchmark_data/metadata_index_150k.parquet")
print(f"Total records: {len(df)}")
print(df[["source_dataset", "instrument", "collision_energy", "lipid_id"]].head())

# Filter by instrument domain
orbitrap_records = df[df["instrument"].str.contains("Orbitrap", na=False)]
print(f"Orbitrap runs: {len(orbitrap_records)}")
```

### Loading Sample JSONs and Running Arbitration
```bash
python3 cli.py predict --input benchmark_data/samples/grade_A/108_630_start_211__PC(35:1)+HCOO_pred.json
```

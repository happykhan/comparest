# S. aureus RefSeq MLST Analysis

Comparative analysis of Multi-Locus Sequence Typing (MLST) data between NCBI RefSeq reference genomes and clinical isolates from the ATB database.

## Overview

This project performs large-scale MLST typing of *Staphylococcus aureus* genomes and compares the diversity and distribution of Sequence Types (STs) between reference databases and clinical samples.

## Project Structure

```
.
├── do_mlst.py                    # Generate SLURM batch jobs for MLST analysis
├── summarise_results.py          # Concatenate and process MLST output files
├── compare_plot.py               # Compare and visualize ST distributions
├── mlst_jobs/                    # SLURM job scripts and outputs
│   ├── scripts/                  # Generated batch scripts
│   ├── outputs/                  # Individual MLST results (TSV files)
│   └── logs/                     # Job execution logs
├── ncbi_dataset/                 # NCBI RefSeq genome data
│   └── data/                     # Genome assemblies organized by accession
├── saureus.mlst.tsv             # Combined MLST results from RefSeq
└── st_comparison_*.tsv           # Comparison analysis tables
```

## Workflow

### 1. Run MLST Analysis on RefSeq Genomes

```bash
# Generate SLURM batch job scripts
python3 do_mlst.py --data-dir ncbi_dataset/data --max-jobs 100

# Submit jobs to SLURM
cd mlst_jobs
bash run_all_mlst_batches.sh
```

This will:
- Find all genome assemblies in `ncbi_dataset/data/`
- Split them into parallel SLURM jobs
- Run `mlst` to determine sequence types
- Save results to `mlst_jobs/outputs/`

### 2. Consolidate Results

```bash
python3 summarise_results.py
```

This combines all individual MLST output files and transforms genome paths into clean identifiers:
- Input: `ncbi_dataset/data/GCA_000009005.1/GCA_000009005.1_ASM900v1_genomic.fna`
- Output ID: `GCA_000009005.1_ASM900v1_genomic`

### 3. Compare with Clinical Database

```bash
python3 compare_plot.py
```

Generates comprehensive comparison between RefSeq and ATB databases:
- ST frequency distributions
- Diversity metrics
- Overlap analysis
- Publication-quality plots

## Key Results

### Database Statistics

| Database | Samples | Unique STs | Most Common ST |
|----------|---------|------------|----------------|
| **RefSeq** | 3,956 | 297 | ST8 (20.1%) |
| **ATB** | 115,782 | 2,282 | ST8 (15.1%) |

### Top 5 Sequence Types

| ST | RefSeq | ATB | Total | Description |
|----|--------|-----|-------|-------------|
| 8 | 796 | 17,529 | 18,325 | USA300 MRSA |
| 5 | 558 | 13,476 | 14,034 | USA100 MRSA |
| 22 | 115 | 12,244 | 12,359 | EMRSA-15 |
| 398 | 276 | 8,315 | 8,591 | Livestock-associated |
| 30 | 164 | 6,132 | 6,296 | Southwest Pacific clone |

### Key Findings

- ✅ RefSeq captures all major epidemic clones (ST5, ST8, ST22, ST30, ST45)
- ⚠️ RefSeq represents only 13% of known ST diversity
- 📊 1,985 STs found in clinical samples are absent from RefSeq
- 🔬 ST8 and ST5 dominate both databases, confirming their global importance

## Output Files

### Plots
- `st_comparison.png` / `st_comparison.pdf` - Multi-panel visualization showing:
  - Top STs in each database
  - Side-by-side comparison
  - Cumulative diversity curves
  - Statistical summaries

### Data Tables
- `st_comparison_full.tsv` - Complete comparison of all 2,282 STs
- `st_comparison_top.tsv` - Top 50 STs by combined frequency
- `saureus.mlst.tsv` - Consolidated RefSeq MLST results

### Documentation
- `COMPARISON_SUMMARY.md` - Detailed interpretation and implications

## Requirements

### Software Dependencies
- Python 3.11+
- [mlst](https://github.com/tseemann/mlst) - MLST typing tool
- [pixi](https://pixi.sh/) - Package manager (optional, for reproducibility)
- SLURM - Job scheduling system

### Python Packages
```bash
pip install matplotlib pandas numpy
```

Or using the project environment:
```bash
pixi install
```

## Data Sources

### RefSeq Genomes
Downloaded from NCBI using `datasets`:
```bash
datasets download genome taxon "Staphylococcus aureus" \
  --reference --assembly-source RefSeq
```

### ATB Database
Clinical MLST data: `saureus_atb_mlst_results (1).tsv (1).xz`

## Citation

If you use this analysis pipeline, please cite:
- [mlst](https://github.com/tseemann/mlst) by Torsten Seemann
- [PubMLST](https://pubmlst.org/) - S. aureus MLST scheme

## License

This project is provided as-is for research purposes.

## Contact

For questions or issues, please open an issue on GitHub.

---

**Author:** rva470  
**Repository:** happykhan/comparest  
**Last Updated:** October 2025

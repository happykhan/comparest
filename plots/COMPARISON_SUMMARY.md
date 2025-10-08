# S. aureus MLST Comparison: RefSeq vs ATB Database

## Summary Statistics

### RefSeq Database (NCBI Reference Genomes)
- **Total samples analyzed:** 3,956
- **Unique STs identified:** 297
- **Most common ST:** ST8 (n=796, 20.1%)
- **Top 5 STs account for:** 53.9% of samples

### ATB Database (Real-world Clinical Isolates)
- **Total samples analyzed:** 115,782
- **Unique STs identified:** 2,282
- **Most common ST:** ST8 (n=17,529, 15.1%)
- **Top 5 STs account for:** 60.4% of samples

### ST Overlap Analysis
- **Shared STs between databases:** 297 (all RefSeq STs are in ATB)
- **ATB-only STs:** 1,985
- **RefSeq represents:** 13.0% of all known STs

## Key Findings

### 1. Common Dominant STs
Both databases show similar dominant STs, indicating RefSeq captures the most epidemiologically important lineages:

| Rank | ST  | RefSeq Count | ATB Count | Total   | RefSeq % | ATB %  |
|------|-----|--------------|-----------|---------|----------|--------|
| 1    | 8   | 796          | 17,529    | 18,325  | 20.1%    | 15.1%  |
| 2    | 5   | 558          | 13,476    | 14,034  | 14.1%    | 11.6%  |
| 3    | 22  | 115          | 12,244    | 12,359  | 2.9%     | 10.6%  |
| 4    | 398 | 276          | 8,315     | 8,591   | 7.0%     | 7.2%   |
| 5    | 30  | 164          | 6,132     | 6,296   | 4.1%     | 5.3%   |

### 2. RefSeq Bias Observations
- **ST8** is over-represented in RefSeq (20.1% vs 15.1% in ATB)
- **ST22** is under-represented in RefSeq (2.9% vs 10.6% in ATB)
- **ST105** shows strong RefSeq bias (3.2% vs 1.2% in ATB)

### 3. Diversity Comparison
- RefSeq has **7.7x fewer unique STs** than the ATB database
- ATB contains 1,985 STs not present in RefSeq, representing rarer lineages
- RefSeq captures the "core" diversity used in most reference studies

### 4. Clinical vs Reference Representation
- **ATB (Clinical):** More diverse, includes rare and emerging STs
- **RefSeq (Reference):** Focused on well-characterized, historically important lineages
- The overlap suggests RefSeq is adequate for studying major S. aureus lineages
- However, RefSeq may miss emerging or geographically restricted STs

## Implications

### For Reference-based Studies:
✅ **Good coverage** of dominant epidemic clones (ST5, ST8, ST22, ST30, etc.)
✅ **Suitable** for comparative genomics of major lineages
⚠️ **Limited** for rare ST analysis or comprehensive population studies
⚠️ **May miss** emerging or regional STs

### For Clinical Surveillance:
📊 The ATB database provides a more comprehensive view of circulating diversity
📊 ~87% of STs in clinical samples are not represented in RefSeq
📊 Useful for understanding the full spectrum of S. aureus population structure

## Files Generated

1. **st_comparison.png / st_comparison.pdf** - Comprehensive visualization with:
   - Top ST frequencies in each database
   - Side-by-side comparison
   - Cumulative diversity curves
   - Statistical summary

2. **st_comparison_full.tsv** - Complete comparison table (2,282 STs)
3. **st_comparison_top.tsv** - Top 50 STs by combined frequency

## Interpretation Notes

- **ST8** (USA300): Major MRSA lineage, well-represented in both
- **ST5** (USA100): Major MRSA lineage, well-represented in both  
- **ST22** (EMRSA-15): European epidemic clone, relatively under-represented in RefSeq
- **ST398**: Livestock-associated MRSA, decent representation in both
- **ST30** (Southwest Pacific clone): Moderate representation

The RefSeq database appears to be curated to include representative genomes of epidemiologically significant lineages rather than proportional representation of clinical diversity.

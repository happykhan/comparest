#!/usr/bin/env python3
"""
Compare and plot ST (Sequence Type) frequencies between RefSeq and ATB databases.
"""

import lzma
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import pandas as pd
import numpy as np


def read_refseq_mlst(filepath):
    """
    Read MLST results from RefSeq data.
    Format: genome_id, scheme, ST, alleles...
    Column 3 (index 2) is the ST.
    """
    sts = []
    with open(filepath, 'r', encoding='utf-8') as f:
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 3:
                st = fields[2]
                # Filter out non-numeric STs
                if st.isdigit():
                    sts.append(int(st))
    return sts


def read_atb_mlst(filepath):
    """
    Read MLST results from ATB database (compressed).
    Format: Sample, Scheme, ST, Alleles
    Column 3 (index 2) is the ST.
    """
    sts = []
    with lzma.open(filepath, 'rt', encoding='utf-8') as f:
        # Skip header
        next(f)
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 3:
                st = fields[2]
                # Filter out non-numeric STs (like '-' for unknown)
                if st.isdigit():
                    sts.append(int(st))
    return sts


def plot_st_frequencies(refseq_sts, atb_sts, top_n=30):
    """
    Create comprehensive plots comparing ST frequencies between databases.
    """
    # Count frequencies
    refseq_counts = Counter(refseq_sts)
    atb_counts = Counter(atb_sts)
    
    # Get top STs from each dataset
    top_refseq = set([st for st, _ in refseq_counts.most_common(top_n)])
    top_atb = set([st for st, _ in atb_counts.most_common(top_n)])
    top_combined = sorted(top_refseq | top_atb)
    
    # Create figure with multiple subplots
    fig = plt.figure(figsize=(20, 12))
    
    # 1. Top STs in RefSeq
    ax1 = plt.subplot(2, 3, 1)
    top_refseq_data = refseq_counts.most_common(top_n)
    sts_refseq, counts_refseq = zip(*top_refseq_data) if top_refseq_data else ([], [])
    bars1 = ax1.bar(range(len(sts_refseq)), counts_refseq, color='steelblue', alpha=0.7)
    ax1.set_xlabel('ST', fontsize=10)
    ax1.set_ylabel('Frequency', fontsize=10)
    ax1.set_title(f'Top {top_n} STs in RefSeq (n={len(refseq_sts)})', fontsize=12, fontweight='bold')
    ax1.set_xticks(range(len(sts_refseq)))
    ax1.set_xticklabels(sts_refseq, rotation=90, fontsize=8)
    ax1.grid(axis='y', alpha=0.3)
    
    # 2. Top STs in ATB
    ax2 = plt.subplot(2, 3, 2)
    top_atb_data = atb_counts.most_common(top_n)
    sts_atb, counts_atb = zip(*top_atb_data) if top_atb_data else ([], [])
    bars2 = ax2.bar(range(len(sts_atb)), counts_atb, color='coral', alpha=0.7)
    ax2.set_xlabel('ST', fontsize=10)
    ax2.set_ylabel('Frequency', fontsize=10)
    ax2.set_title(f'Top {top_n} STs in ATB (n={len(atb_sts)})', fontsize=12, fontweight='bold')
    ax2.set_xticks(range(len(sts_atb)))
    ax2.set_xticklabels(sts_atb, rotation=90, fontsize=8)
    ax2.grid(axis='y', alpha=0.3)
    
    # 3. Side-by-side comparison of top combined STs
    ax3 = plt.subplot(2, 3, 3)
    x = np.arange(len(top_combined[:top_n]))
    width = 0.35
    
    refseq_vals = [refseq_counts.get(st, 0) for st in top_combined[:top_n]]
    atb_vals = [atb_counts.get(st, 0) for st in top_combined[:top_n]]
    
    ax3.bar(x - width/2, refseq_vals, width, label='RefSeq', color='steelblue', alpha=0.7)
    ax3.bar(x + width/2, atb_vals, width, label='ATB', color='coral', alpha=0.7)
    ax3.set_xlabel('ST', fontsize=10)
    ax3.set_ylabel('Frequency', fontsize=10)
    ax3.set_title('Side-by-side Comparison', fontsize=12, fontweight='bold')
    ax3.set_xticks(x)
    ax3.set_xticklabels(top_combined[:top_n], rotation=90, fontsize=8)
    ax3.legend()
    ax3.grid(axis='y', alpha=0.3)
    
    # 4. ST diversity comparison (cumulative)
    ax4 = plt.subplot(2, 3, 4)
    refseq_sorted = sorted(refseq_counts.values(), reverse=True)
    atb_sorted = sorted(atb_counts.values(), reverse=True)
    
    refseq_cumsum = np.cumsum(refseq_sorted) / sum(refseq_sorted) * 100
    atb_cumsum = np.cumsum(atb_sorted) / sum(atb_sorted) * 100
    
    ax4.plot(range(len(refseq_cumsum)), refseq_cumsum, label='RefSeq', color='steelblue', linewidth=2)
    ax4.plot(range(len(atb_cumsum)), atb_cumsum, label='ATB', color='coral', linewidth=2)
    ax4.axhline(y=50, color='gray', linestyle='--', alpha=0.5)
    ax4.axhline(y=90, color='gray', linestyle='--', alpha=0.5)
    ax4.set_xlabel('Number of STs (ranked by frequency)', fontsize=10)
    ax4.set_ylabel('Cumulative % of samples', fontsize=10)
    ax4.set_title('ST Diversity (Cumulative Distribution)', fontsize=12, fontweight='bold')
    ax4.legend()
    ax4.grid(alpha=0.3)
    ax4.set_xlim(0, min(200, max(len(refseq_cumsum), len(atb_cumsum))))
    
    # 5. Log-scale comparison
    ax5 = plt.subplot(2, 3, 5)
    refseq_vals_log = [refseq_counts.get(st, 0.1) for st in top_combined[:top_n]]
    atb_vals_log = [atb_counts.get(st, 0.1) for st in top_combined[:top_n]]
    
    ax5.bar(x - width/2, refseq_vals_log, width, label='RefSeq', color='steelblue', alpha=0.7)
    ax5.bar(x + width/2, atb_vals_log, width, label='ATB', color='coral', alpha=0.7)
    ax5.set_xlabel('ST', fontsize=10)
    ax5.set_ylabel('Frequency (log scale)', fontsize=10)
    ax5.set_title('Log-scale Comparison', fontsize=12, fontweight='bold')
    ax5.set_xticks(x)
    ax5.set_xticklabels(top_combined[:top_n], rotation=90, fontsize=8)
    ax5.set_yscale('log')
    ax5.legend()
    ax5.grid(axis='y', alpha=0.3)
    
    # 6. Venn-style comparison (text summary)
    ax6 = plt.subplot(2, 3, 6)
    ax6.axis('off')
    
    refseq_unique_sts = set(refseq_counts.keys())
    atb_unique_sts = set(atb_counts.keys())
    
    shared_sts = refseq_unique_sts & atb_unique_sts
    refseq_only = refseq_unique_sts - atb_unique_sts
    atb_only = atb_unique_sts - refseq_unique_sts
    
    # Calculate samples in shared STs
    refseq_shared_samples = sum(refseq_counts[st] for st in shared_sts)
    atb_shared_samples = sum(atb_counts[st] for st in shared_sts)
    
    summary_text = f"""
    SUMMARY STATISTICS
    
    RefSeq Database:
    • Total samples: {len(refseq_sts):,}
    • Unique STs: {len(refseq_unique_sts):,}
    • Samples in shared STs: {refseq_shared_samples:,} ({refseq_shared_samples/len(refseq_sts)*100:.1f}%)
    • Most common ST: {refseq_counts.most_common(1)[0][0] if refseq_counts else 'N/A'} (n={refseq_counts.most_common(1)[0][1] if refseq_counts else 0})
    
    ATB Database:
    • Total samples: {len(atb_sts):,}
    • Unique STs: {len(atb_unique_sts):,}
    • Samples in shared STs: {atb_shared_samples:,} ({atb_shared_samples/len(atb_sts)*100:.1f}%)
    • Most common ST: {atb_counts.most_common(1)[0][0] if atb_counts else 'N/A'} (n={atb_counts.most_common(1)[0][1] if atb_counts else 0})
    
    Overlap:
    • Shared STs: {len(shared_sts):,}
    • RefSeq-only STs: {len(refseq_only):,}
    • ATB-only STs: {len(atb_only):,}
    
    Top 5 Shared STs (by combined frequency):
    """
    
    # Add top shared STs
    shared_combined = [(st, refseq_counts[st], atb_counts[st]) 
                       for st in shared_sts]
    shared_combined.sort(key=lambda x: x[1] + x[2], reverse=True)
    
    for i, (st, ref_count, atb_count) in enumerate(shared_combined[:5], 1):
        summary_text += f"\n    {i}. ST{st}: RefSeq={ref_count}, ATB={atb_count}"
    
    ax6.text(0.05, 0.95, summary_text, transform=ax6.transAxes,
             fontsize=9, verticalalignment='top', fontfamily='monospace',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))
    
    plt.tight_layout()
    plt.savefig('st_comparison.png', dpi=300, bbox_inches='tight')
    plt.savefig('st_comparison.pdf', bbox_inches='tight')
    print("Plots saved as 'st_comparison.png' and 'st_comparison.pdf'")
    
    return refseq_counts, atb_counts, shared_sts, refseq_only, atb_only


def create_detailed_comparison_table(refseq_counts, atb_counts, shared_sts, top_n=50):
    """
    Create a detailed comparison table of top STs.
    """
    # Get all STs present in either dataset
    all_sts = set(refseq_counts.keys()) | set(atb_counts.keys())
    
    # Create comparison data
    comparison_data = []
    for st in all_sts:
        ref_count = refseq_counts.get(st, 0)
        atb_count = atb_counts.get(st, 0)
        total = ref_count + atb_count
        
        comparison_data.append({
            'ST': st,
            'RefSeq_Count': ref_count,
            'ATB_Count': atb_count,
            'Total': total,
            'RefSeq_Pct': ref_count / len(list(refseq_counts.elements())) * 100 if ref_count > 0 else 0,
            'ATB_Pct': atb_count / len(list(atb_counts.elements())) * 100 if atb_count > 0 else 0,
            'In_Both': st in shared_sts
        })
    
    # Create DataFrame and sort by total count
    df = pd.DataFrame(comparison_data)
    df = df.sort_values('Total', ascending=False)
    
    # Save full table
    df.to_csv('st_comparison_full.tsv', sep='\t', index=False)
    print(f"\nFull comparison table saved to 'st_comparison_full.tsv' ({len(df)} STs)")
    
    # Save top N table
    df_top = df.head(top_n)
    df_top.to_csv('st_comparison_top.tsv', sep='\t', index=False)
    print(f"Top {top_n} STs saved to 'st_comparison_top.tsv'")
    
    return df


def main():
    # File paths
    refseq_file = Path("complete_genome_filter_outputs/refseq_filtered_mlst.tsv")
    atb_file = Path("mlst_results/saureus_atb_mlst_results.tsv.xz")
    
    # Check files exist
    if not refseq_file.exists():
        print(f"Error: {refseq_file} not found!")
        return
    if not atb_file.exists():
        print(f"Error: {atb_file} not found!")

        # Create output directory for plots if
        return
    
    print("Reading RefSeq MLST data...")
    refseq_sts = read_refseq_mlst(refseq_file)
    print(f"  Loaded {len(refseq_sts)} samples with valid STs")
    
    print("\nReading ATB MLST data...")
    atb_sts = read_atb_mlst(atb_file)
    print(f"  Loaded {len(atb_sts)} samples with valid STs")
    
    print("\nGenerating comparison plots...")
    refseq_counts, atb_counts, shared_sts, refseq_only, atb_only = plot_st_frequencies(
        refseq_sts, atb_sts, top_n=30
    )
    
    print("\nCreating detailed comparison tables...")
    df = create_detailed_comparison_table(refseq_counts, atb_counts, shared_sts, top_n=50)
    
    print("\n" + "="*60)
    print("ANALYSIS COMPLETE")
    print("="*60)
    print(f"\nTop 10 STs by combined frequency:")
    print(df.head(10)[['ST', 'RefSeq_Count', 'ATB_Count', 'Total']].to_string(index=False))


if __name__ == "__main__":
    main()

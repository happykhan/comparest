#!/usr/bin/env python3
"""
Extract genome assembly QC statistics from Staphylococcus aureus JSON file.
Creates a summary table with assembly stats, completeness, and contamination metrics.
"""

import json
from pathlib import Path
import csv


def extract_genome_stats(report):
    """
    Extract relevant statistics from a single genome report.
    
    Args:
        report: Dictionary containing genome report data
        
    Returns:
        Dictionary with extracted statistics
    """
    stats = {}
    
    # Basic info
    stats['sample'] = report.get('accession', 'NA')
    
    # Organism info
    organism = report.get('organism', {})
    stats['species'] = organism.get('organism_name', 'NA')
    
    # Assembly stats - convert strings to integers
    assembly_stats = report.get('assembly_stats', {})
    stats['total_length'] = int(assembly_stats.get('total_sequence_length', 0))
    stats['no_of_contigs'] = int(assembly_stats.get('number_of_contigs', 0))
    stats['N50'] = int(assembly_stats.get('contig_n50', 0))
    stats['N50n'] = int(assembly_stats.get('contig_l50', 0))
    # gc_content = gc_count / atgc_count 
    # Calculate gc_content = gc_count / atgc_count
    gc_count = int(assembly_stats.get('gc_count', 0))
    atgc_count = int(assembly_stats.get('atgc_count', 0))
    if atgc_count > 0:
        stats['gc_content'] = round(gc_count / atgc_count, 4)
    else:
        stats['gc_content'] = 0
    stats['scaffold_n50'] = int(assembly_stats.get('scaffold_n50', 0))
    stats['scaffold_l50'] = int(assembly_stats.get('scaffold_l50', 0))
    
    # Calculate mean contig length
    if stats['no_of_contigs'] > 0:
        stats['mean_length'] = round(stats['total_length'] / stats['no_of_contigs'], 2)
    else:
        stats['mean_length'] = 0
    
    # Longest and shortest - not directly available, set placeholders
    stats['longest'] = 'NA'
    stats['shortest'] = 'NA'
    
    # N_count and Gaps - not in this JSON format
    stats['N_count'] = 0
    stats['Gaps'] = 0
    
    # CheckM info for completeness and contamination
    checkm_info = report.get('checkm_info', {})
    stats['completeness'] = round(checkm_info.get('completeness', 0), 2)
    stats['contamination'] = round(checkm_info.get('contamination', 0), 2)
    
    # Annotation stats for coding sequences
    annotation_info = report.get('annotation_info', {})
    annotation_stats = annotation_info.get('stats', {})
    gene_counts = annotation_stats.get('gene_counts', {})
    stats['total_coding_sequences'] = int(gene_counts.get('protein_coding', 0))
    
    # Genome size (same as total_length)
    stats['genome_size'] = stats['total_length']
    
    # Sample (duplicate of accession for compatibility)
    stats['Sample'] = stats['sample']
    
    # Contig_N50 (duplicate for compatibility)
    stats['Contig_N50'] = stats['N50']
    
    return stats


def create_qc_table(json_file, output_file):
    """
    Create QC table from JSON file.
    
    Args:
        json_file: Path to the JSON file
        output_file: Path to write the TSV output
    """
    print(f"Reading {json_file}...")
    
    with open(json_file, 'r', encoding='utf-8') as f:
        data = json.load(f)
    
    reports = data.get('reports', [])
    print(f"Found {len(reports)} genome reports")
    
    # Extract stats for all genomes
    all_stats = []
    for report in reports:
        stats = extract_genome_stats(report)
        all_stats.append(stats)
    
    # Define column order to match the example
    columns = [
        'sample',
        'total_length',
        'no_of_contigs',
        'mean_length',
        'N50',
        'N50n',
        'species',
        'Sample',
        'completeness',
        'contamination',
        'Contig_N50',
        'total_coding_sequences',
        'genome_size',
        'gc_content'
    ]
    
    # Write to TSV file
    print(f"Writing to {output_file}...")
    with open(output_file, 'w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(all_stats)
    
    print(f"Successfully wrote {len(all_stats)} entries to {output_file}")
    
    # Print summary statistics
    print("\nSummary Statistics:")
    print(f"  Average completeness: {sum(s['completeness'] for s in all_stats) / len(all_stats):.2f}%")
    print(f"  Average contamination: {sum(s['contamination'] for s in all_stats) / len(all_stats):.2f}%")
    print(f"  Average N50: {sum(s['N50'] for s in all_stats) / len(all_stats):.0f} bp")
    print(f"  Average genome size: {sum(s['genome_size'] for s in all_stats) / len(all_stats):.0f} bp")


def main():
    # Create output directory
    output_dir = Path("complete_genome_filter_outputs")
    output_dir.mkdir(exist_ok=True)
    
    # Input and output files
    json_file = Path("on/Staphylococcus aureus.json")
    output_file = output_dir / "refseq_qc_stats.tsv"
    
    if not json_file.exists():
        print(f"Error: {json_file} not found!")
        return
    
    create_qc_table(json_file, output_file)


if __name__ == "__main__":
    main()

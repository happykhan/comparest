#!/usr/bin/env python3
"""
Extract all unique accession codes from the Staphylococcus aureus JSON file
and filter MLST results based on these accessions.
"""

import json
from pathlib import Path


def extract_accessions(json_file):
    """
    Extract all unique RefSeq (GCF_*) accession codes from the JSON file.
    
    Args:
        json_file: Path to the JSON file
        
    Returns:
        Set of unique RefSeq accession codes
    """
    accessions = set()
    
    with open(json_file, 'r', encoding='utf-8') as f:
        data = json.load(f)
        
        # The JSON has a 'reports' array with genome data
        reports = data.get('reports', [])
        
        for report in reports:
            # Get current_accession (RefSeq only - starts with GCF_)
            if 'accession' in report:
                acc = report['accession']
                if acc.startswith('GCF_'):
                    accessions.add(acc)
    
    return accessions


def filter_mlst_results(accessions, mlst_file, output_file):
    """
    Filter MLST results to only include entries matching the RefSeq accessions.
    
    Args:
        accessions: Set of RefSeq accession codes
        mlst_file: Path to the MLST TSV file
        output_file: Path to write filtered results
        
    Returns:
        Number of matching entries found
    """
    if not mlst_file.exists():
        print(f"Warning: MLST file {mlst_file} not found, skipping filtering")
        return 0
    
    matched_count = 0
    
    with open(mlst_file, 'r', encoding='utf-8') as inf, \
         open(output_file, 'w', encoding='utf-8') as outf:
        
        for line in inf:
            line = line.strip()
            if not line:
                continue
            
            # Get the genome ID (first column)
            genome_id = line.split('\t')[0]
            
            # Check if any RefSeq accession is in the genome ID
            # Genome IDs are like: GCA_000009005.1_ASM900v1_genomic
            # We want to match the accession part
            for acc in accessions:
                # Convert GCF_ to GCA_ to match the genome naming
                gca_acc = acc.replace('GCF_', 'GCA_')
                if gca_acc.split('.')[0] in genome_id:
                    outf.write(line + '\n')
                    matched_count += 1
                    break
    
    return matched_count


def main():
    # Create output directory
    output_dir = Path("complete_genome_filter_outputs")
    output_dir.mkdir(exist_ok=True)
    
    json_file = Path("on/Staphylococcus aureus.json")
    
    if not json_file.exists():
        print(f"Error: {json_file} not found!")
        return
    
    print(f"Reading {json_file}...")
    accessions = extract_accessions(json_file)
    
    # Sort for consistent output
    sorted_accessions = sorted(accessions)
    
    # Print summary
    print(f"\nFound {len(sorted_accessions)} unique RefSeq accession codes")
    print("\nFirst 20 accessions:")
    for acc in sorted_accessions[:20]:
        print(f"  {acc}")
    
    # Save to output folder
    output_file = output_dir / "refseq_accessions.txt"
    with open(output_file, 'w', encoding='utf-8') as f:
        for acc in sorted_accessions:
            f.write(f"{acc}\n")
    
    print(f"\nAll accessions saved to: {output_file}")
    
    print(f"\nTotal RefSeq (GCF_*) accessions: {len(sorted_accessions)}")
    
    # Filter MLST results
    print("\nFiltering MLST results...")
    mlst_file = Path("mlst_results/saureus.mlst.tsv")
    filtered_mlst_file = output_dir / "refseq_filtered_mlst.tsv"
    
    matched_count = filter_mlst_results(accessions, mlst_file, filtered_mlst_file)
    
    if matched_count > 0:
        print(f"Found {matched_count} matching MLST entries")
        print(f"Filtered MLST results saved to: {filtered_mlst_file}")
    else:
        print("No matching MLST entries found")


if __name__ == "__main__":
    main()

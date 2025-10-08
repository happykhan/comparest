#!/usr/bin/env python3
"""
Concatenate all MLST output files and transform the first column.
Converts paths like: ncbi_dataset/data/GCA_000009005.1/GCA_000009005.1_ASM900v1_genomic.fna
To: GCA_000009005.1_ASM900v1_genomic
"""

from pathlib import Path


def extract_genome_id(file_path):
    """
    Extract genome ID from the full file path.
    
    Args:
        file_path: Path like ncbi_dataset/data/GCA_000009005.1/GCA_000009005.1_ASM900v1_genomic.fna
    
    Returns:
        Genome ID like GCA_000009005.1_ASM900v1_genomic
    """
    # Get the filename without extension
    filename = Path(file_path).stem
    return filename


def main():
    # Define paths
    outputs_dir = Path("mlst_jobs/outputs")
    output_file = Path("saureus.mlst.tsv")
    
    # Check if outputs directory exists
    if not outputs_dir.exists():
        print(f"Error: Directory {outputs_dir} not found!")
        return
    
    # Get all TSV files in the outputs directory
    tsv_files = sorted(outputs_dir.glob("*.tsv"))
    
    if not tsv_files:
        print(f"Error: No TSV files found in {outputs_dir}")
        return
    
    print(f"Found {len(tsv_files)} TSV files to process")
    
    # Process all files and write to output
    with open(output_file, 'w', encoding='utf-8') as outf:
        for tsv_file in tsv_files:
            with open(tsv_file, 'r', encoding='utf-8') as inf:
                for line in inf:
                    line = line.strip()
                    if not line:
                        continue
                    
                    # Split the line by tabs
                    fields = line.split('\t')
                    
                    if fields:
                        # Transform the first column
                        fields[0] = extract_genome_id(fields[0])
                        
                        # Write the modified line
                        outf.write('\t'.join(fields) + '\n')
    
    print(f"Successfully wrote combined results to {output_file}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Convert processed SHAPE data to RNAfold webserver format

This script converts our processed SHAPE data into the two-column format
required by RNAfold webserver (position, reactivity_value).
"""

import numpy as np
import os
from pathlib import Path

def parse_cleaned_shapes(filepath):
    """Parse our cleaned SHAPE file format"""
    shapes = {}
    current_rna = None
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                current_rna = line[1:].strip()
            elif line and current_rna is not None:
                # Parse reactivity values
                values = []
                for val in line.split():
                    try:
                        values.append(float(val))
                    except ValueError:
                        values.append(-999)  # Handle any parsing issues
                shapes[current_rna] = np.array(values)
                current_rna = None
    
    return shapes

def parse_cleaned_structures(filepath):
    """Parse our cleaned structure file to get sequences"""
    rna_data = {}
    current_rna = None
    current_sequence = None
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                current_rna = line[1:].strip()
                current_sequence = None
            elif line and current_rna is not None:
                if current_sequence is None:
                    # This is the sequence line
                    current_sequence = line
                else:
                    # This is the structure line
                    rna_data[current_rna] = {
                        'sequence': current_sequence,
                        'structure': line
                    }
                    current_rna = None
                    current_sequence = None
    
    return rna_data

def convert_to_rnafold_format(rna_name, sequence, reactivities, output_dir):
    """
    Convert SHAPE data to RNAfold format
    
    Args:
        rna_name (str): Name of the RNA
        sequence (str): RNA sequence  
        reactivities (np.array): SHAPE reactivity values
        output_dir (str): Output directory
    """
    # Create output directory
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Create FASTA file for sequence
    fasta_file = Path(output_dir) / f"{rna_name}.fasta"
    with open(fasta_file, 'w') as f:
        f.write(f">{rna_name}\n")
        f.write(f"{sequence}\n")
    
    # Create SHAPE reactivity file in RNAfold format
    shape_file = Path(output_dir) / f"{rna_name}_shape.dat"
    with open(shape_file, 'w') as f:
        for pos, (nucleotide, reactivity) in enumerate(zip(sequence, reactivities), 1):
            if reactivity == -999:
                # Skip positions with no data or use -999 as specified
                f.write(f"{pos}\t{nucleotide}\t-999\n")
            else:
                f.write(f"{pos}\t{nucleotide}\t{reactivity:.6f}\n")
    
    # Create simplified two-column format (position, reactivity)
    shape_simple_file = Path(output_dir) / f"{rna_name}_shape_simple.dat"
    with open(shape_simple_file, 'w') as f:
        for pos, reactivity in enumerate(reactivities, 1):
            if reactivity != -999:  # Only include positions with valid data
                f.write(f"{pos}\t{reactivity:.6f}\n")
    
    return fasta_file, shape_file, shape_simple_file

def create_rnafold_instructions(rna_name, output_dir):
    """Create instruction file for RNAfold usage"""
    instructions_file = Path(output_dir) / f"{rna_name}_rnafold_instructions.txt"
    with open(instructions_file, 'w') as f:
        f.write(f"RNAfold Instructions for {rna_name}\n")
        f.write("=" * 50 + "\n\n")
        f.write("Files generated:\n")
        f.write(f"  1. {rna_name}.fasta - Input sequence in FASTA format\n")
        f.write(f"  2. {rna_name}_shape.dat - SHAPE data (3-column format)\n")
        f.write(f"  3. {rna_name}_shape_simple.dat - SHAPE data (2-column format)\n\n")
        f.write("Command line usage:\n")
        f.write(f"  RNAfold --shape={rna_name}_shape_simple.dat < {rna_name}.fasta\n\n")
        f.write("RNAfold webserver usage:\n")
        f.write("  1. Go to: http://rna.tbi.univie.ac.at/cgi-bin/RNAWebSuite/RNAfold.cgi\n")
        f.write(f"  2. Paste sequence from {rna_name}.fasta\n")
        f.write(f"  3. Upload SHAPE file: {rna_name}_shape_simple.dat\n")
        f.write("  4. Select 'Use SHAPE reactivity data' option\n")
        f.write("  5. Submit for folding prediction\n\n")
        f.write("SHAPE file format explanation:\n")
        f.write("  Column 1: Position (1-based)\n")
        f.write("  Column 2: Reactivity value (0-3, -999 for no data)\n")
        f.write("  - Values near 0: Likely paired/constrained\n")
        f.write("  - Values > 0.7: Likely unpaired/flexible\n")
    
    return instructions_file

def main():
    """Main conversion function"""
    # Input files
    shapes_file = "outputs/cleaned_data/cleaned_shapes.shape"
    structures_file = "outputs/cleaned_data/cleaned_structures.txt"
    
    # Output directory
    output_dir = "outputs/rnafold_format"
    
    # Check if input files exist
    if not Path(shapes_file).exists():
        print(f"Error: {shapes_file} not found")
        return
    
    if not Path(structures_file).exists():
        print(f"Error: {structures_file} not found")
        return
    
    print("Converting SHAPE data to RNAfold format...")
    
    # Parse input files
    shapes = parse_cleaned_shapes(shapes_file)
    structures = parse_cleaned_structures(structures_file)
    
    # Convert each RNA
    converted_count = 0
    for rna_name in shapes.keys():
        if rna_name in structures:
            sequence = structures[rna_name]['sequence']
            reactivities = shapes[rna_name]
            
            # Check sequence and reactivity lengths match
            if len(sequence) != len(reactivities):
                print(f"Warning: {rna_name} sequence length ({len(sequence)}) != reactivity length ({len(reactivities)})")
                continue
            
            # Convert to RNAfold format
            fasta_file, shape_file, shape_simple_file = convert_to_rnafold_format(
                rna_name, sequence, reactivities, output_dir
            )
            
            # Create instructions
            instructions_file = create_rnafold_instructions(rna_name, output_dir)
            
            print(f"✓ Converted {rna_name}")
            print(f"  - Sequence: {fasta_file}")
            print(f"  - SHAPE data: {shape_simple_file}")
            print(f"  - Instructions: {instructions_file}")
            
            converted_count += 1
        else:
            print(f"Warning: No structure data found for {rna_name}")
    
    print(f"\nConversion complete! Processed {converted_count} RNAs")
    print(f"Output directory: {output_dir}")
    
    # Create summary README
    readme_file = Path(output_dir) / "README.md"
    with open(readme_file, 'w') as f:
        f.write("# RNAfold Format Conversion Results\n\n")
        f.write("This directory contains SHAPE data converted to RNAfold webserver format.\n\n")
        f.write("## Files for each RNA:\n")
        f.write("- `{rna_name}.fasta` - Sequence in FASTA format\n")
        f.write("- `{rna_name}_shape_simple.dat` - SHAPE reactivities (2-column format)\n")
        f.write("- `{rna_name}_shape.dat` - SHAPE reactivities (3-column format with nucleotides)\n")
        f.write("- `{rna_name}_rnafold_instructions.txt` - Usage instructions\n\n")
        f.write("## RNAfold Webserver Usage:\n")
        f.write("1. Visit: http://rna.tbi.univie.ac.at/cgi-bin/RNAWebSuite/RNAfold.cgi\n")
        f.write("2. Paste sequence from `.fasta` file\n")
        f.write("3. Upload corresponding `_shape_simple.dat` file\n")
        f.write("4. Enable 'Use SHAPE reactivity data' option\n")
        f.write("5. Submit for structure prediction\n\n")
        f.write("## SHAPE Data Format:\n")
        f.write("```\n")
        f.write("position    reactivity\n")
        f.write("1           0.134\n")
        f.write("2           0.044\n")
        f.write("3           0.057\n")
        f.write("...\n")
        f.write("```\n\n")
        f.write("- Position: 1-based nucleotide position\n")
        f.write("- Reactivity: 0-3 scale (higher = more flexible/unpaired)\n")
        f.write("- Missing data excluded from files\n")
    
    print(f"Created README: {readme_file}")

if __name__ == "__main__":
    main()
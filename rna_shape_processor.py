#!/usr/bin/env python3
"""
RNA SHAPE Data Processing Script

This script processes RNA secondary structures and SHAPE reactivity data:
1. Removes pseudoknots from reference structures
2. Clips SHAPE reactivities to 3, replaces negative values with 0, nan with -999
3. Creates bar plots with color-coded reactivities and pairing annotations
"""

import numpy as np
import matplotlib.pyplot as plt
import re
import sys
from pathlib import Path

def parse_structure_file(filepath):
    """
    Parse RNA structure file and extract RNA names, sequences, and structures.
    
    Args:
        filepath (str): Path to structure file
        
    Returns:
        dict: Dictionary with RNA names as keys and {'sequence': seq, 'structure': struct} as values
    """
    rna_data = {}
    current_rna = None
    current_sequence = None
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # RNA name line
                current_rna = line[1:].strip()
                current_sequence = None
            elif line and current_rna is not None:
                if current_sequence is None:
                    # This is the sequence line (first non-header line)
                    current_sequence = line
                else:
                    # This is the structure line (second non-header line)
                    rna_data[current_rna] = {
                        'sequence': current_sequence,
                        'structure': line
                    }
                    current_rna = None
                    current_sequence = None
    
    return rna_data

def remove_pseudoknots(structure):
    """
    Remove pseudoknots (indicated by <> brackets) from RNA structure.
    
    Args:
        structure (str): RNA secondary structure with possible pseudoknots
        
    Returns:
        str: Structure with pseudoknots removed (replaced with dots)
    """
    # Replace all characters within <> brackets with dots
    cleaned = re.sub(r'<[^>]*>', lambda m: '.' * len(m.group(0)), structure)
    # Also remove any remaining < or > characters
    cleaned = cleaned.replace('<', '.').replace('>', '.')
    return cleaned

def parse_shape_file(filepath):
    """
    Parse SHAPE reactivity file.
    
    Args:
        filepath (str): Path to SHAPE file
        
    Returns:
        dict: Dictionary with RNA names as keys and reactivity arrays as values
    """
    shapes = {}
    current_rna = None
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # RNA name line
                current_rna = line[1:].strip()
            elif line and current_rna is not None:
                # SHAPE data line
                values = []
                for val in line.split():
                    try:
                        if val.lower() == 'nan':
                            values.append(np.nan)
                        else:
                            values.append(float(val))
                    except ValueError:
                        values.append(np.nan)
                shapes[current_rna] = np.array(values)
                current_rna = None
    
    return shapes

def process_shape_data(shape_array):
    """
    Process SHAPE reactivity data:
    - Clip values to maximum of 3
    - Replace negative values with 0
    - Replace nan values with -999
    
    Args:
        shape_array (np.array): Raw SHAPE reactivity data
        
    Returns:
        np.array: Processed SHAPE data
    """
    processed = shape_array.copy()
    
    # Replace nan with -999
    processed[np.isnan(processed)] = -999
    
    # Replace negative values with 0 (except -999)
    processed[processed < 0] = 0
    processed[processed == 0] = 0  # Ensure -999 stays as -999
    processed[np.isnan(shape_array)] = -999  # Restore -999 for original nan values
    
    # Clip values to maximum of 3 (excluding -999)
    mask = processed != -999
    processed[mask] = np.clip(processed[mask], 0, 3)
    
    return processed

def get_pairing_state(structure):
    """
    Determine pairing state for each nucleotide position.
    
    Args:
        structure (str): RNA secondary structure
        
    Returns:
        list: List of 'paired' or 'unpaired' for each position
    """
    pairing_state = []
    for char in structure:
        if char in '(){}[]':
            pairing_state.append('paired')
        else:
            pairing_state.append('unpaired')
    return pairing_state

def plot_shape_data(rna_name, shape_data, structure, output_dir='outputs/plots'):
    """
    Create bar plot of SHAPE reactivities with color coding and pairing annotations.
    
    Args:
        rna_name (str): Name of the RNA
        shape_data (np.array): Processed SHAPE reactivity data
        structure (str): RNA secondary structure (without pseudoknots)
        output_dir (str): Directory to save the plot
    """
    # Filter out -999 values for plotting
    plot_mask = shape_data != -999
    plot_positions = np.arange(len(shape_data))[plot_mask]
    plot_values = shape_data[plot_mask]
    
    if len(plot_values) == 0:
        print(f"Warning: No valid SHAPE data to plot for {rna_name}")
        return
    
    # Color coding based on reactivity levels
    colors = []
    for val in plot_values:
        if val < 0.3:
            colors.append('blue')    # Low reactivity
        elif val <= 0.7:
            colors.append('yellow')  # Medium reactivity
        else:
            colors.append('red')     # High reactivity
    
    # Create the plot
    fig, ax = plt.subplots(figsize=(max(12, len(plot_positions) * 0.1), 6))
    
    # Create bar plot
    bars = ax.bar(plot_positions + 1, plot_values, color=colors, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    # Add pairing state annotations
    pairing_state = get_pairing_state(structure)
    
    # Add thin black lines at the top to indicate pairing state
    y_max = max(plot_values) if len(plot_values) > 0 else 3
    annotation_height = y_max * 1.05
    
    for i, pos in enumerate(plot_positions):
        if pos < len(pairing_state):
            if pairing_state[pos] == 'paired':
                # Thin black line for paired nucleotides
                ax.plot([pos + 0.6, pos + 1.4], [annotation_height, annotation_height], 
                       color='black', linewidth=1.0, alpha=0.8)
    
    # Formatting
    ax.set_xlabel('Nucleotide Position')
    ax.set_ylabel('SHAPE Reactivity')
    ax.set_title(f'SHAPE Reactivities for {rna_name}')
    ax.set_ylim(0, y_max * 1.15)
    
    # Add legend
    from matplotlib.patches import Rectangle
    legend_elements = [
        Rectangle((0, 0), 1, 1, facecolor='blue', alpha=0.8, label='Low (<0.3)'),
        Rectangle((0, 0), 1, 1, facecolor='yellow', alpha=0.8, label='Medium (0.3-0.7)'),
        Rectangle((0, 0), 1, 1, facecolor='red', alpha=0.8, label='High (>0.7)'),
        plt.Line2D([0], [0], color='black', linewidth=1.0, label='Paired nucleotides')
    ]
    ax.legend(handles=legend_elements, loc='upper right')
    
    # Determine RNA type and create appropriate subfolder
    rna_type = determine_rna_type(rna_name)
    type_dir = Path(output_dir) / "by_rna_type" / rna_type
    type_dir.mkdir(parents=True, exist_ok=True)
    
    # Save the plot in type-specific folder
    output_path = type_dir / f"{rna_name.replace(' ', '_')}_shape_plot.png"
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    
    # Also save to all_plots folder
    all_plots_dir = Path(output_dir) / "all_plots"
    all_plots_dir.mkdir(parents=True, exist_ok=True)
    all_plots_path = all_plots_dir / f"{rna_name.replace(' ', '_')}_shape_plot.png"
    plt.savefig(all_plots_path, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"Saved plot: {output_path}")

def determine_rna_type(rna_name):
    """
    Determine RNA type based on name for folder organization.
    
    Args:
        rna_name (str): Name of the RNA
        
    Returns:
        str: RNA type folder name
    """
    name_lower = rna_name.lower()
    
    if 'riboswitch' in name_lower:
        return 'riboswitch'
    elif any(x in name_lower for x in ['rrna', '16s', '23s', '5s']):
        return 'rRNA'
    elif 'trna' in name_lower:
        return 'tRNA'
    elif 'intron' in name_lower:
        return 'intron'
    elif any(x in name_lower for x in ['virus', 'viral']):
        return 'virus'
    else:
        return 'other'

def save_cleaned_structures(rna_data, output_file):
    """
    Save sequences and cleaned structures to file.
    
    Args:
        rna_data (dict): Dictionary of RNA names and {'sequence': seq, 'structure': struct}
        output_file (str): Output file path
    """
    with open(output_file, 'w') as f:
        for rna_name, data in rna_data.items():
            f.write(f">{rna_name}\n")
            f.write(f"{data['sequence']}\n")
            f.write(f"{data['structure']}\n")

def save_cleaned_shapes(shapes, output_file):
    """
    Save processed SHAPE data to file.
    
    Args:
        shapes (dict): Dictionary of RNA names and processed SHAPE arrays
        output_file (str): Output file path
    """
    with open(output_file, 'w') as f:
        for rna_name, shape_array in shapes.items():
            f.write(f">{rna_name}\n")
            # Convert array to string, handling -999 values
            shape_strs = []
            for val in shape_array:
                if val == -999:
                    shape_strs.append('-999')
                else:
                    shape_strs.append(f"{val:.6g}")
            f.write(" ".join(shape_strs) + "\n")

def save_rnafold_format(rna_data, processed_shapes, output_dir):
    """
    Save data in RNAfold webserver format.
    
    Args:
        rna_data (dict): Dictionary with RNA names and {'sequence': seq, 'structure': struct}
        processed_shapes (dict): Dictionary with RNA names and processed SHAPE arrays
        output_dir (str): Output directory for RNAfold format files
    """
    rnafold_dir = Path(output_dir)
    rnafold_dir.mkdir(parents=True, exist_ok=True)
    
    converted_count = 0
    
    for rna_name in rna_data.keys():
        if rna_name in processed_shapes:
            sequence = rna_data[rna_name]['sequence']
            reactivities = processed_shapes[rna_name]
            
            # Check sequence and reactivity lengths match
            if len(sequence) != len(reactivities):
                print(f"Warning: {rna_name} sequence length ({len(sequence)}) != reactivity length ({len(reactivities)})")
                continue
            
            # Create FASTA file for sequence
            fasta_file = rnafold_dir / f"{rna_name}.fasta"
            with open(fasta_file, 'w') as f:
                f.write(f">{rna_name}\n")
                f.write(f"{sequence}\n")
            
            # Create SHAPE reactivity file in RNAfold format (2-column)
            shape_simple_file = rnafold_dir / f"{rna_name}_shape.dat"
            with open(shape_simple_file, 'w') as f:
                for pos, reactivity in enumerate(reactivities, 1):
                    if reactivity != -999:  # Only include positions with valid data
                        f.write(f"{pos}\t{reactivity:.6f}\n")
            
            # Create SHAPE reactivity file with nucleotides (3-column)
            shape_detailed_file = rnafold_dir / f"{rna_name}_shape_with_seq.dat"
            with open(shape_detailed_file, 'w') as f:
                for pos, (nucleotide, reactivity) in enumerate(zip(sequence, reactivities), 1):
                    if reactivity != -999:  # Only include positions with valid data
                        f.write(f"{pos}\t{nucleotide}\t{reactivity:.6f}\n")
            
            # Create instruction file
            instruction_file = rnafold_dir / f"{rna_name}_instructions.txt"
            with open(instruction_file, 'w') as f:
                f.write(f"RNAfold Instructions for {rna_name}\n")
                f.write("=" * 50 + "\n\n")
                f.write("Files generated:\n")
                f.write(f"  1. {rna_name}.fasta - Input sequence\n")
                f.write(f"  2. {rna_name}_shape.dat - SHAPE data (2-column)\n")
                f.write(f"  3. {rna_name}_shape_with_seq.dat - SHAPE data (3-column)\n\n")
                f.write("RNAfold webserver usage:\n")
                f.write("  1. Visit: http://rna.tbi.univie.ac.at/cgi-bin/RNAWebSuite/RNAfold.cgi\n")
                f.write(f"  2. Paste sequence from {rna_name}.fasta\n")
                f.write(f"  3. Upload SHAPE file: {rna_name}_shape.dat\n")
                f.write("  4. Enable 'Use SHAPE reactivity data' option\n")
                f.write("  5. Submit for structure prediction\n\n")
                f.write("Command line usage:\n")
                f.write(f"  RNAfold --shape={rna_name}_shape.dat < {rna_name}.fasta\n\n")
                f.write("SHAPE file format:\n")
                f.write("  Column 1: Position (1-based)\n")
                f.write("  Column 2: Reactivity (0-3 scale)\n")
                f.write("  - Low (0-0.3): Likely paired\n")
                f.write("  - High (>0.7): Likely unpaired\n")
            
            converted_count += 1
    
    # Create main README for RNAfold directory
    readme_file = rnafold_dir / "README.md"
    with open(readme_file, 'w') as f:
        f.write("# RNAfold Format Files\n\n")
        f.write("This directory contains SHAPE data formatted for RNAfold webserver.\n\n")
        f.write("## Quick Start\n")
        f.write("1. Choose an RNA from the list below\n")
        f.write("2. Visit: http://rna.tbi.univie.ac.at/cgi-bin/RNAWebSuite/RNAfold.cgi\n")
        f.write("3. Copy sequence from `{rna_name}.fasta`\n")
        f.write("4. Upload `{rna_name}_shape.dat` file\n")
        f.write("5. Enable SHAPE data option and submit\n\n")
        f.write("## Files for Each RNA\n")
        f.write("- `.fasta` - Sequence file\n")
        f.write("- `_shape.dat` - SHAPE reactivities (2-column format)\n")
        f.write("- `_shape_with_seq.dat` - SHAPE reactivities (3-column with nucleotides)\n")
        f.write("- `_instructions.txt` - Detailed usage instructions\n\n")
        f.write(f"## Available RNAs ({converted_count} total)\n")
        
        # Group RNAs by type
        rna_types = {}
        for rna_name in rna_data.keys():
            if rna_name in processed_shapes:
                rna_type = determine_rna_type(rna_name)
                if rna_type not in rna_types:
                    rna_types[rna_type] = []
                rna_types[rna_type].append(rna_name)
        
        for rna_type, rnas in sorted(rna_types.items()):
            f.write(f"\n### {rna_type.upper()}\n")
            for rna in sorted(rnas):
                f.write(f"- {rna}\n")
    
    return converted_count

def main():
    """Main execution function."""
    # Input files
    structure_file = "small_weeks_set_structure.txt"
    shape_file = "small_weeks_set.shape"
    
    # Create output directories
    output_dirs = [
        "outputs/cleaned_data",
        "outputs/plots/by_rna_type",
        "outputs/plots/all_plots",
        "outputs/original_data",
        "outputs/rnafold_format"
    ]
    
    for directory in output_dirs:
        Path(directory).mkdir(parents=True, exist_ok=True)
    
    # Output files
    cleaned_structure_file = "outputs/cleaned_data/cleaned_structures.txt"
    cleaned_shape_file = "outputs/cleaned_data/cleaned_shapes.shape"
    
    # Check if input files exist
    if not Path(structure_file).exists():
        print(f"Error: {structure_file} not found")
        sys.exit(1)
    
    if not Path(shape_file).exists():
        print(f"Error: {shape_file} not found")
        sys.exit(1)
    
    print("Processing RNA SHAPE data...")
    
    # Parse input files
    print("Parsing structure file...")
    rna_data = parse_structure_file(structure_file)
    
    print("Parsing SHAPE file...")
    shapes = parse_shape_file(shape_file)
    
    # Process structures - remove pseudoknots
    print("Removing pseudoknots from structures...")
    cleaned_rna_data = {}
    for rna_name, data in rna_data.items():
        cleaned_rna_data[rna_name] = {
            'sequence': data['sequence'],
            'structure': remove_pseudoknots(data['structure'])
        }
    
    # Process SHAPE data
    print("Processing SHAPE reactivities...")
    processed_shapes = {}
    for rna_name, shape_array in shapes.items():
        processed_shapes[rna_name] = process_shape_data(shape_array)
    
    # Save cleaned data
    print(f"Saving cleaned structures to {cleaned_structure_file}...")
    save_cleaned_structures(cleaned_rna_data, cleaned_structure_file)
    
    print(f"Saving processed SHAPE data to {cleaned_shape_file}...")
    save_cleaned_shapes(processed_shapes, cleaned_shape_file)
    
    # Generate RNAfold format files
    print("Generating RNAfold webserver format files...")
    rnafold_count = save_rnafold_format(cleaned_rna_data, processed_shapes, "outputs/rnafold_format")
    
    # Create plots for each RNA
    print("Creating SHAPE reactivity plots...")
    plot_count = 0
    for rna_name in cleaned_rna_data.keys():
        if rna_name in processed_shapes:
            try:
                plot_shape_data(rna_name, processed_shapes[rna_name], 
                              cleaned_rna_data[rna_name]['structure'])
                plot_count += 1
            except Exception as e:
                print(f"Error plotting {rna_name}: {e}")
    
    print(f"\nProcessing complete!")
    print(f"- Processed {len(cleaned_rna_data)} RNA structures")
    print(f"- Processed {len(processed_shapes)} SHAPE datasets")
    print(f"- Created {plot_count} plots")
    print(f"- Generated {rnafold_count} RNAfold format files")
    print(f"- Output files: {cleaned_structure_file}, {cleaned_shape_file}")
    print(f"- RNAfold format directory: outputs/rnafold_format/")

if __name__ == "__main__":
    main()
# RNAfold Format Files

This directory contains SHAPE data formatted for RNAfold webserver.

## Quick Start
1. Choose an RNA from the list below
2. Visit: http://rna.tbi.univie.ac.at/cgi-bin/RNAWebSuite/RNAfold.cgi
3. Copy sequence from `{rna_name}.fasta`
4. Upload `{rna_name}_shape.dat` file
5. Enable SHAPE data option and submit

## Files for Each RNA
- `.fasta` - Sequence file
- `_shape.dat` - SHAPE reactivities (2-column format)
- `_shape_with_seq.dat` - SHAPE reactivities (3-column with nucleotides)
- `_instructions.txt` - Detailed usage instructions

## Available RNAs (20 total)

### INTRON
- Group_II_intron_O_iheyensis
- Group_I_Intron_T_thermophila
- Group_I_intron_Azoarcus_sp

### OTHER
- p546_bl3

### RRNA
- 5S_rRNA_ecoli
- cdiff_16S
- ecoli_16S
- ecoli_23S
- hvol_16S

### RIBOSWITCH
- Adenine_riboswitch_V_vulnificus
- Fluoride_riboswitch_P_syringae
- Lysine_riboswitch_T_maritime
- M-Box_riboswitch
- Pre-Q1_riboswitch
- SAM_I_riboswitch_T_tengcongensis
- TPP_riboswitch_ecoli
- cyclic_di-GMP_riboswitch

### TRNA
- tRNA_Asp_yeast
- tRNA_phe_ecoli

### VIRUS
- Hepatitis_C_virus_IRES_domain

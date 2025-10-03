import numpy as np

# Load my processed p546_bl3 data
with open('outputs/cleaned_data/cleaned_shapes.shape', 'r') as f:
    lines = f.readlines()
    
for i, line in enumerate(lines):
    if 'p546_bl3' in line:
        p546_line = lines[i+1].strip()
        break

values = np.array([float(x) for x in p546_line.split()])

# Calculate statistics like PDF
valid_data = values[values != -999]  # Exclude -999 values
print('My Statistics:')
print(f'Total positions: {len(valid_data)}')
print(f'Low (<0.3): {np.sum(valid_data < 0.3)}')
print(f'Medium (0.3-0.7): {np.sum((valid_data >= 0.3) & (valid_data <= 0.7))}')
print(f'High (>0.7): {np.sum(valid_data > 0.7)}')
print()
print('PDF Statistics (from document):')
print('Total positions: 155')
print('Low (<0.3): 83') 
print('Medium (0.3-0.7): 36')
print('High (>0.7): 36')
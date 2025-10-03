import numpy as np

# PDF approach
def pdf_process(values):
    processed = values.copy()
    processed = np.clip(processed, 0, 3)
    processed = np.where(np.isnan(processed), -999, processed)
    return processed

# My approach  
def my_process(values):
    processed = values.copy()
    processed[np.isnan(processed)] = -999
    processed[processed < 0] = 0
    processed[np.isnan(values)] = -999
    mask = processed != -999
    processed[mask] = np.clip(processed[mask], 0, 3)
    return processed

# Test data with edge cases
test_data = np.array([3.713, 0.0, -0.5, np.nan, 1.639, 2.297])
print('Original:', test_data)
print('PDF     :', pdf_process(test_data))
print('My code :', my_process(test_data))

# Load actual p546_bl3 data and compare first 10 values
p546_data = np.array([1.067, 0.009, 0.13, 0.205, 0.738, 0.856, 0.131, 0.372, 0.795, 0.905])
print('\n=== p546_bl3 First 10 Values ===')
print('Original:', p546_data)
print('PDF     :', pdf_process(p546_data))
print('My code :', my_process(p546_data))
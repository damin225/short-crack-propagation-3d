import numpy as np

# Define the 1x3 and nx3 numpy arrays
a = np.array([1, 2, 3])
b = np.array([[1, 2, 3], [4, 5, 6], [7, 8, 9]])

# Check if the 1x3 array is in the nx3 array
print(np.all(np.sort(b, axis=1) == np.sort(a), axis=1))
in_array = np.any(np.all(np.sort(b, axis=1) == np.sort(a), axis=1))


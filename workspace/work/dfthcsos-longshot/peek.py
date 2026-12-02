import numpy as np, sys
z = np.load(sys.argv[1])
for k in z.files: print(k, z[k].shape, z[k].dtype)

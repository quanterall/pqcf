"""The dataset of arXiv:1909.02702, Section V.A, from the seeds and the split in the authors' notebook
01_linear_boundary.ipynb (github.com/Zymrael/PortHamiltonianNN, 1b78eee): prints Erlang terms.
    python3 arXiv_1909.02702_points.py > arXiv_1909.02702_points.term      (NumPy and scikit-learn)"""
import numpy as np
from sklearn.model_selection import train_test_split

np.random.seed(1)
c1 = np.random.multivariate_normal([0.6, 0.7], [[0.025, 0.0], [0.0, 0.01]], 1000)
np.random.seed(2)
c2 = np.random.multivariate_normal([0.1, 0.2], [[0.025, 0.0], [0.0, 0.01]], 1000)
lab = np.vstack((np.tile([1.0, 0.0], (1000, 1)), np.tile([0.0, 1.0], (1000, 1))))
xtr, xte, ytr, yte = train_test_split(np.vstack((c1, c2)), lab, test_size=0.25, random_state=42)
for name, x, y in (("train", xtr, ytr), ("test", xte, yte)):
    print("{%s, [%s]}." % (name, ",\n ".join("{%.10f, %.10f, %.1f, %.1f}" % (*u, *l) for u, l in zip(x, y))))

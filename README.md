# Efficient Markovian couplings of reflected Brownian motion in right and isosceles triangles

Zenodo: [doi:10.5281/zenodo.24958424](https://doi.org/10.5281/zenodo.24958424) (all versions).

Yitzchak Shmalo

A coupling of two reflected Brownian motions in a planar domain is efficient if their coupling time has exponential moments of every order below the spectral gap of the Neumann Laplacian. We construct time-homogeneous Markovian couplings of normally reflected Brownian motions that are efficient uniformly in the starting points in every triangle with an angle of at least pi/2 and in every isosceles triangle, in particular in every acute isosceles triangle. In right triangles the construction combines an order-preserving mirror coupling for a coordinatewise order with independent motion until the two points become comparable; isosceles triangles are reduced to right triangles by folding along the median. We also show that the best co-adapted coupling rate tends to the spectral gap as a triangle approaches an isosceles one, and that a synchronous coupling preserving a fixed cone order exists only in triangles with an angle of at least pi/2. Acute scalene triangles remain open.

`main.tex` and [`main.pdf`](main.pdf) are the paper. `python3 code/check_triangles.py` runs the finite-element check of the even and odd eigenvalues on grids with 12, 24 and 48 subdivisions and the exact order-preservation tests of Section 6; its output is `data/triangle-check.txt`. It needs Python 3 with NumPy and SciPy.

# HW2 — Force-Coupling Method for Poisson Problems

This project explores the force-coupling method for solving two-dimensional Poisson problems with immersed boundaries.

## Contents

- `HW2.pdf` — Numerical report and results.
- `HW2.tex` — LaTeX source for the report.
- `code/HW2.m` — MATLAB implementation of the numerical experiments.
- `figures/` — Generated figures, convergence data, and rotating-boundary animation.

## Numerical Experiments

1. **Grid convergence:** Comparison of the standard Poisson solver and immersed-boundary formulation.
2. **IB point spacing:** Investigation of accuracy and computational cost as the number of immersed-boundary points changes.
3. **Homogeneous Poisson problem:** Solution with zero outer boundary conditions and prescribed values along an immersed circle.
4. **Rotating immersed boundary:** Exploratory extension using a rotating three-lobed geometry.

## Running the Code

Run `HW2.m` in MATLAB from the `code` directory. The script generates the numerical results and figures in the adjacent `figures` directory.

The rotating-boundary animation is supplied as `figures/rotating_flower.mp4`. Its generation code is commented out to avoid the computational cost of repeatedly solving the coupled system. 
Remove the block-comment delimiters around that section to regenerate the animation.

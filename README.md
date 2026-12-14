# Cantilever Beam Structural Analysis

This aerospace structures project compares experimental cantilever beam deflections with Euler-Bernoulli beam theory, a MATLAB finite element model, and displacement results from SOLIDWORKS.

## Experimental setup

- Free span: 4.00 in
- Specimen width: 1.45 in
- Thickness: 0.79 mm
- Assumed aluminum elastic modulus: 10 million psi
- Six applied tip loads from 0.1344 to 0.7656 lbf
- Three loading and unloading cycles

## Computational methodology

The analytical model uses the tip deflection equation `w = PL^3/(3EI)`. The finite element model assembles four cubic Hermite Euler-Bernoulli beam elements, applies fixed-root boundary conditions, and solves for the tip displacement at each load. An assertion checks agreement between the two idealized models. Experimental measurements and precomputed SOLIDWORKS resultant displacements are included in the script for comparison.

The analysis evaluates mean displacement, standard deviation, repeatability, loading-unloading differences, percentage error, and root mean square error. Differences from measurements should be interpreted in light of the idealized boundary conditions, assumed material properties, measurement uncertainty, and linear beam assumptions.

## Running the analysis

Open `Cantilever_Beam_Analysis.m` in MATLAB (R2020a or newer recommended for `exportgraphics`) and run it, or enter:

```matlab
Cantilever_Beam_Analysis
```

The script creates a `cantilever_results` directory containing:

| File | Description |
| --- | --- |
| `comparison.csv` | Experimental statistics, model predictions, and errors |
| `load_deflection.pdf` | Experimental and computational load-deflection comparison |
| `hysteresis.pdf` | Loading-unloading displacement differences by cycle |

SOLIDWORKS is not required to run the MATLAB script; the simulation displacement values are embedded in the code. The original SOLIDWORKS model is not included.

## Tools and concepts

MATLAB, SOLIDWORKS, structural mechanics, Euler-Bernoulli beam theory, finite element stiffness assembly, experimental validation, and data visualization.

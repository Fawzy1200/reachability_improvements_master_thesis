Note: this file was AI-generated, then revised by the user.

# Reachability Improvements — Master's Thesis Evaluation Code

This repository contains the MATLAB evaluation scripts and utility functions for data-driven reachability analysis (DDRA) of discrete-time linear systems using coefficient-space over-approximations of constrained matrix zonotopes (CMZs), compared against plain matrix zonotopes (MZs), constrained matrix zonotopes (CMZs), Kronecker/lifting CMZ-CZ multiplication workarounds, and exact multiplication using constrained polynomial zonotopes (CPZs).

---

## Repository Structure

### Evaluation & Verification Scripts (Root)

| Script | Description |
| :--- | :--- |
| `coeff_approx_compare.m` | Compares the five coefficient-space over-approximation approaches (interval hull, ellipsoid-heuristic rotation, Manopt-optimized rotation, Scott et al. constraint reduction, and Rego et al. constraint reduction) in terms of projected volume, runtime, and 3-step reachable sets. |
| `coeff_approx_multistart.m` | Runs multi-start Riemannian L-BFGS (`Manopt`) optimization over $SO(n)$ to evaluate sensitivity of the optimized-rotation box volume to random initializations. |
| `coefficient_space_plot.m` | Visualizes 2D projections of the exact coefficient-space polytope and its zonotopic over-approximations. |
| `proposed_methods_comparison.m` | Compares the three CMZ–CZ multiplication workarounds (Kronecker, Lifting, and Coefficient-Space Approximation) against plain MZ and model-based reachability. |
| `compare_other_ddra.m` | Compares plain MZ, CMZ, the proposed coefficient-space approximation (ellipsoid heuristic), and exact multiplication (CPZ) across different order reduction thresholds (`1000`, `500`, `200`). |
| `side_info_comparison.m` | Same comparison as `compare_other_ddra.m` with structural side information (state decoupling) incorporated into the model set. |
| `plotReachComparison.m` | Standalone plotting script to render 2D projections from workspace variables (`X0`, `X_model`, `X_data_methods`, `methods`, `plot_opts`) using CORA's `plot` and `plotCPZ2D_outer`. |
| `verify_ellipsoid_containment.m` | Verifies empirical containment of simulated true-system trajectories (standard + extreme points) inside the reachable sets produced by the ellipsoidal heuristic and lifting approaches. |
| `verify_ellipsoid_side_info_containment.m` | Verifies empirical trajectory containment for the ellipsoidal heuristic with side information incorporated. |
| `verify_coeff_approx_containment.m` | Loads a saved `coeff_approx_compare.m` workspace (`diag_var_30_start_rescale_final.mat`) and verifies trajectory containment for all five coefficient-space over-approximation methods. |

### Utilities (`utilities/`)

| Function | Description |
| :--- | :--- |
| `cmz2mz_ellipsoidHeu.m` | Over-approximates a CMZ with a plain MZ using the maximum-volume inscribed ellipsoid heuristic rotation in the projected coefficient space. |
| `cmz2mz_rotOpt.m` | Over-approximates a CMZ with a plain MZ using Riemannian L-BFGS (`Manopt`) over $SO(n)$ to minimize the log-volume of the rotated bounding box. |
| `optimizeBoxRotation.m` | Core Riemannian L-BFGS routine (using Danskin's theorem + Gurobi LPs) that finds an orthogonal rotation minimizing the bounding-box log-volume of a polytope. |
| `scott_conRed.m` | Constraint reduction for constrained zonotopes following Scott et al. (2016). |
| `rego_conRed.m` | Simplified constraint reduction for constrained zonotopes following Rego et al. (ellipsoidal weight heuristic). |
| `ExactMulti.m` | Exact multiplication of a vectorized constrained (polynomial) matrix zonotope with a constrained polynomial zonotope (`conPolyZono`). |
| `reduceToOrder.m` | Consistent representation-size order reduction wrapper for `zonotope`, `conZonotope` (raw generator order $\gamma/n$), and `conPolyZono` (tight $(h+q+z)/n$ cap) without modifying CORA's built-in `reduce`. |
| `plotCPZ2D_outer.m` | Sound 2D outer-approximation plotting for `conPolyZono` via boundary-only factor splitting, lifted `conZonotope` enclosures, Gurobi support-function LPs, Sutherland–Hodgman clipping, and Cyrus–Beck boundary testing. |

---

## Requirements

- **MATLAB** (tested on **R2024b**) with the Control System Toolbox (`ss`, `c2d`).
- **CORA** (tested on **CORA v2026.1.0**): <https://cora.in.tum.de/>
- **Gurobi** (MATLAB interface, used for LPs in `optimizeBoxRotation`, `plotCPZ2D_outer`, and `coeff_approx_*`).
- **MOSEK** (used by CORA's maximum-volume inscribed ellipsoid solver in `cmz2mz_ellipsoidHeu` and `coeff_approx_compare`).
- **YALMIP** (used by CORA / SDP interfaces).
- **Manopt** (required only for `optimizeBoxRotation.m`, `cmz2mz_rotOpt.m`, `coeff_approx_compare.m`, and `coeff_approx_multistart.m`): <https://www.manopt.org/>

### Quick Setup

Add this repository (including `utilities/`) and the dependencies above to your MATLAB path:

```matlab
addpath(genpath('path/to/reachability_improvements_master_thesis'));
```

---

## Required / Recommended CORA Modifications

These scripts were run against a slightly modified local copy of **CORA v2026.1.0**. If you use an unmodified CORA installation, you may encounter plotting issues (or different behavior) unless you apply the following small patches:

1. **Hollow plotting support (`'Filled', false`) — `CORA/global/functions/verbose/plot/readPlotOptions.m` (around line 391):**
   Add the `elseif` branch below inside the `switch purpose` block so `'Filled', false` renders hollow outlines cleanly:
   ```matlab
   elseif (~isempty(filled) && ~filled) || strcmp(facecolor, 'none')
       % Force explicit hollow rendering if requested
       NVpairs = [NVpairs, 'FaceColor', 'none', 'Color', usedEdgeColor];
   ```

2. **Default 2D vertex projection algorithm — `CORA/contSet/@contSet/projVertices.m` (line 50):**
   Change the default algorithm from `'angle'` to `'supportFunc'` for more reliable 2D plotting of constrained zonotopes:
   ```matlab
   [dims,alg] = setDefaultValues({[1,2],'supportFunc'},varargin);
   ```

3. **Optional — Single-threaded MOSEK for reproducible runtime benchmarks (`CORA/contSet/@polytope/ellipsoid.m`, line 257):**
   ```matlab
   param.MSK_IPAR_NUM_THREADS = 1;
   [~,res] = mosekopt('minimize echo(0)',prob,param);
   ```

4. **Optional — Parallelotope helper bugfix (`CORA/contSet/@ellipsoid/private/priv_encZonotope.m`, line 51):**
   Change `Z = enc_parallelotope(E);` to `Z = priv_encParallelotope(E);`.

Maybe we will do a PR for that later.
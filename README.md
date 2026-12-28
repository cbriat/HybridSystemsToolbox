<p align="center">
  <img src="assets/logo.svg" width="140" height="140" alt="Hybrid Systems Toolbox logo: a bouncing ball">
</p>

<h1 align="center">Hybrid Systems Toolbox</h1>

<p align="center">MATLAB functions for the stability analysis and stabilization of linear impulsive, switched and sampled-data systems under dwell-time constraints.</p>

<p align="center">
  <a href="https://ko-fi.com/cbriat"><img alt="Support me on Ko-fi" src="https://img.shields.io/badge/support%20me-Ko--fi-ff5e5b?style=for-the-badge&logo=ko-fi&logoColor=white"></a>
</p>

<p align="center">
  <a href="https://github.com/cbriat/HybridSystemsToolbox/releases/latest"><img alt="Latest release" src="https://img.shields.io/github/v/release/cbriat/HybridSystemsToolbox"></a>
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green.svg"></a>
  <img alt="MATLAB" src="https://img.shields.io/badge/MATLAB-SOSTOOLS-orange.svg">
</p>

The toolbox implements the clock-dependent Lyapunov conditions of the papers listed below. Each function turns a stability or stabilization problem under a minimum, maximum or range dwell-time constraint into a sum-of-squares program, solves it with SOSTOOLS, and returns the Lyapunov certificate and, for design problems, the controller gains. Simulation functions plot the trajectories of the resulting systems.

## Contents

| Folder | System class | Paper |
|---|---|---|
| [`Autom2013_Impulsive`](Autom2013_Impulsive) | Linear impulsive and aperiodic sampled-data systems | Automatica, 2013 |
| [`SCL2014_Switched`](SCL2014_Switched) | Linear switched systems | Systems & Control Letters, 2015 |
| [`Autom2016_StochasticImpulsive`](Autom2016_StochasticImpulsive) | Linear stochastic impulsive and sampled-data systems | Automatica, 2016 |

Each folder holds the functions, one `Example_*.m` script per function and the paper as a PDF.

### Linear impulsive and sampled-data systems

Systems `dx/dt = A x` between impulses and `x+ = J x` at impulse times. Stabilization adds `Bc u` to the flow and `Bd u` to the jumps.

| Function | Problem |
|---|---|
| `MinDT_Impulsive_Stability`, `MinDT_Impulsive_Stabilization` | Minimum dwell-time |
| `MaxDT_Impulsive_Stability`, `MaxDT_Impulsive_Stabilization` | Maximum dwell-time |
| `RangeDT_Impulsive_Stability`, `RangeDT_Impulsive_Stabilization` | Range dwell-time |
| `RangeDT_Sampled_Data_Stability`, `RangeDT_Sampled_Data_Stabilization` | Aperiodic sampling with sampling periods in a range |
| `SimImpSyst`, `SimImpSystOut` | Simulation and plots |

### Linear switched systems

Systems `dx/dt = A_i x` that switch between modes `i`, with `A` given as a cell array of matrices.

| Function | Problem |
|---|---|
| `MinDT_Switched_Stability`, `MinDT_Switched_Stabilization` | Minimum dwell-time |
| `RangeDT_Switched_Stability`, `RangeDT_Switched_Stabilization` | Mode-dependent range dwell-time |
| `SimSwSyst` | Simulation and plots |

### Linear stochastic impulsive and sampled-data systems

Impulsive systems with multiplicative noise on the flow (`Ec`) and on the jumps (`Ed`). Stability is mean-square stability.

| Function | Problem |
|---|---|
| `MinDT_Impulsive_MSStability`, `MinDT_Impulsive_MSStabilization` | Minimum dwell-time |
| `MaxDT_Impulsive_MSStability` | Maximum dwell-time |
| `RangeDT_Impulsive_MSStability` | Range dwell-time |
| `RangeDT_Sampled_Data_MSStability`, `RangeDT_Sampled_Data_MSStabilization` | Aperiodic sampling with sampling periods in a range |
| `SimStochImpSyst`, `SimStochImpSystPaths` | Simulation of the first two moments and of sample paths |

## Requirements

- MATLAB.
- [SOSTOOLS](https://github.com/oxfordcontrol/SOSTOOLS), a recent version (the functions use `sospolymatrixvar` and `sosmatrixineq`).
- The semidefinite programming solver [SeDuMi](https://github.com/sqlp/sedumi), which SOSTOOLS calls by default.
- The Symbolic Math Toolbox, for `RangeDT_Impulsive_Stabilization`, `RangeDT_Switched_Stabilization` and the a-posteriori checks in some example scripts.

## Installation

```matlab
% after installing SOSTOOLS and SeDuMi and adding them to the path
addpath(genpath('path/to/HybridSystemsToolbox'))
```

You can also download the archive of the [latest release](https://github.com/cbriat/HybridSystemsToolbox/releases/latest).

## Quick start

Check whether the impulsive system below is stable for every sequence of impulse times spaced by at least `T`.

```matlab
A = [-1 0;
      1 -2];
J = [2 1;
     1 3];
T = 1.2;   % minimum dwell-time
d = 6;     % degree of the polynomials in the SOS program

[R, P, info] = MinDT_Impulsive_Stability(A, J, T, d);

if info.problem == 0
    disp('Stable under the minimum dwell-time T.')
end
```

`info.problem == 0` means that the solver found a feasible solution with no numerical problems: `info.problem = 100*pinf + 10*dinf + numerr`. `R` is the clock-dependent matrix of the Lyapunov function `V(x, tau) = x'*R(tau)*x`, and `P = R(T)`.

The example scripts go further: they solve a problem, check the Lyapunov conditions a posteriori on a grid, and simulate the system. They pause between steps. Run them from their folder, for instance

```matlab
cd Autom2013_Impulsive
Example_MinDT_Impulsive_Stabilization
```

## Citing

If you use these functions, please cite the paper that describes the method you use:

- C. Briat, Convex conditions for robust stability analysis and stabilization of linear aperiodic impulsive and sampled-data systems under dwell-time constraints, *Automatica*, 49(11), pp. 3449–3457, 2013. [doi:10.1016/j.automatica.2013.08.022](https://doi.org/10.1016/j.automatica.2013.08.022)
- C. Briat, Convex conditions for robust stabilization of uncertain switched systems with guaranteed minimum and mode-dependent dwell-time, *Systems & Control Letters*, 78, pp. 63–72, 2015. [doi:10.1016/j.sysconle.2015.01.012](https://doi.org/10.1016/j.sysconle.2015.01.012)
- C. Briat, Stability analysis and stabilization of stochastic linear impulsive, switched and sampled-data systems under dwell-time constraints, *Automatica*, 74, pp. 279–287, 2016. [doi:10.1016/j.automatica.2016.08.001](https://doi.org/10.1016/j.automatica.2016.08.001)

and this repository:

```bibtex
@misc{Briat:HybridSystemsToolbox,
  author       = {Corentin Briat},
  title        = {Hybrid Systems Toolbox},
  year         = {2026},
  version      = {1.0.0},
  publisher    = {GitHub},
  howpublished = {\url{https://github.com/cbriat/HybridSystemsToolbox}}
}
```

GitHub also offers these references in other formats through the "Cite this repository" button, from [`CITATION.cff`](CITATION.cff).

## Feedback

Please report problems and questions in the [issues](https://github.com/cbriat/HybridSystemsToolbox/issues), or write to corentin@briat.info. Changes between versions are listed in the [changelog](CHANGELOG.md).

## License and credits

<a href="https://github.com/cbriat"><img src="https://raw.githubusercontent.com/cbriat/cbriat/HEAD/logos/svg/t1e-seal-indigo.svg" width="64" height="64" align="right" alt="CB seal"></a>

MIT, see [LICENSE](LICENSE). Copyright (c) 2026 Corentin Briat. If you use these functions, please cite this repository (see the citation above).

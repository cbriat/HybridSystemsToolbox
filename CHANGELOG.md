# Changelog

## 1.1.0 (2026-12-28)

New folder `SCL2015_NAHS2021_LPV` for LPV systems with jumps and piecewise constant or piecewise differentiable parameters, from the Systems & Control Letters 2015 and Nonlinear Analysis: Hybrid Systems 2021 papers.

- Stability analysis under constant, minimum and range dwell-time: `ConstantDT_LPV_Stability`, `MinDT_LPV_Stability`, `RangeDT_LPV_Stability`.
- Stabilization by timer-dependent gain-scheduled state feedback under constant and minimum dwell-time: `ConstantDT_LPV_Stabilization`, `MinDT_LPV_Stabilization`.
- Stabilization by timer-independent gain-scheduled state feedback under minimum dwell-time: `MinDT_LPV_Stabilization_TimerIndependent`.
- Gain-scheduled sampled-data stabilization under aperiodic sampling: `RangeDT_LPV_Sampled_Data_Stabilization`.
- Simulation of LPV systems with jumps: `SimLPVImpSyst`.
- One example script per function, from the papers.

The parameter set can be a box or a set defined by polynomial inequalities and equalities, and the parameter rates can be bounded by a box or by vertices that depend on the parameters. The functions reproduce the published results: the minimum dwell-times of Example 14 (Fig. 1 data at rho_max = 5) and of Example 15 (Table 1, d = 2, nu = 0 and 0.3) are bracketed, and the stabilization problems of Section 4.3 and Examples 22 and 23 are feasible with the published settings.

Example 15 (Example 9 of the 2015 paper): the matrix printed in both papers has typos. Entries (3,1) and (4,1) are -5*v*rho/4 (printed -3*v*rho/4) and entry (4,2) is -v*(rho1+2*rho2) (printed v*(rho1-2*rho2)). The example script uses the matrix of the original computations, which reproduces the published values.

## 1.0.0 (2026-12-28)

First open-source release. The functions were previously distributed as compiled MATLAB P-files.

- All functions are now distributed as MATLAB source files (`.m`), under the MIT license.
- Removed the P-file duplicates of the switched-system example scripts.
- `RangeDT_Sampled_Data_MSStabilization`: the input check required `E2` to be square, although `E2` multiplies the input and is `n x m`. Any call with a single input failed.
- `Example_RangeDT_Sampled_Data_Stability` was a copy of the impulsive example and never called `RangeDT_Sampled_Data_Stability`. It now runs the sampled-data example. A second sampled-data example, `Example_RangeDT_Sampled_Data_Stability2`, was added.
- Sampled-data examples: the a-posteriori check of the discrete-time Lyapunov condition multiplied by `-P` instead of subtracting `P`, and used the wrong transition matrix. It now checks `Phi(theta)'*Pr*Phi(theta) - Pr < 0` with the transition matrix between sampling instants.
- Five example scripts (`Example_MinDT_Impulsive_Stabilization`, `Example_MaxDT_Impulsive_Stabilization`, `Example_MinDT_Impulsive_MSStability`, `Example_MaxDT_Impulsive_MSStability`, `Example_MinDT_Impulsive_MSStabilization`) wrote `X''` for a transpose in the a-posteriori check, which MATLAB reads as `X`. The check now uses `X'`.
- Switched-system examples: the Lyapunov matrices of the modes were normalized separately, which breaks the conditions that couple them. They are now normalized by a common factor.
- `Example_MinDT_Impulsive_MSStabilization`: the continuous-time check said the eigenvalues must be positive. They must be negative.
- `Example_RangeDT_Sampled_Data_Stabilization`: defined the missing `options` argument of the simulation.
- `Example_RangeDT_Sampled_Data_MSStability`: removed an unfinished simulation step that called undefined variables.
- `Example_RangeDT_Sampled_Data_MSStabilization`: the noise gain reused the name `alpha`, which shifted `A` in the a-posteriori check.
- Added a README, a license, a citation file and this changelog.

All 19 example scripts were run with MATLAB R2025a, SOSTOOLS and SeDuMi. Every SOS program is solved (`info.problem == 0`), and every a-posteriori Lyapunov check is satisfied.

# Changelog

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

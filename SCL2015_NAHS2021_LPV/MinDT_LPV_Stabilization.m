function [Kc,Kd,X,Uc,Ud,info] = MinDT_LPV_Stabilization(A,Bc,J,Bd,param,T,d,opt)
% Copyright (C)2026 Corentin Briat
% Code associated with the papers
%   "Stability analysis and stabilization of LPV systems with jumps and (piecewise)
%   differentiable parameters using continuous and sampled-data controllers",
%   Nonlinear Analysis: Hybrid Systems, 2021 (Theorem 17), and
%   "Stability analysis and control of a class of LPV systems with piecewise constant
%   parameters", Systems & Control Letters, 2015 (Theorem 11).
%
% Solves the state-feedback stabilization problem under a minimum dwell-time
% constraint for the LPV system with jumps
%              dx/dt = A(tau,rho(t))*x + Bc(tau,rho(t))*uc,    t in (t_k, t_k+1]
%              x(t_k^+) = J(rho(t_k))*x(t_k) + Bd(rho(t_k))*ud(k)
% where t_k+1 - t_k >= T, using the timer-dependent gain-scheduled controller
%              uc(t_k+tau) = Kc(min(tau,T),rho(t_k+tau))*x(t_k+tau)
%              ud(k) = Kd(rho(t_k))*x(t_k)
%
% [Kc,Kd,X,Uc,Ud,info] = MinDT_LPV_Stabilization(A,Bc,J,Bd,param,T,d)
% [Kc,Kd,X,Uc,Ud,info] = MinDT_LPV_Stabilization(A,Bc,J,Bd,param,T,d,opt)
%
%  - A, J, param, T, d and opt are as in MinDT_LPV_Stability
%  - Bc is the input matrix of the flow, numeric or polynomial in the parameters and,
%    optionally, in the timer variable tau
%  - Bd is the input matrix of the jumps, numeric or polynomial in the parameters. Use
%    Bd = [] when there is no control input at the jumps.
%  - Kc is a function handle: Kc(tau,rho) is the continuous-time gain for the timer
%    value tau and the parameter vector rho. It is locked at Kc(T,rho) for tau >= T.
%  - Kd is a function handle: Kd(rho) is the discrete-time gain ([] when Bd = []).
%  - X, Uc and Ud are the polynomial matrices of the solution, with
%    Kc(tau,rho) = Uc(tau,rho)*inv(X(tau,rho)) and Kd(rho) = Ud(rho)*inv(X(T,rho))
%  - info contains various information about the outcome of the solvers. The problem
%    is solved if info.problem == 0.

if(nargin<7)
    error('Argument missing');
end
if(nargin<8), opt = struct(); end

[Kc,Kd,X,Uc,Ud,info] = lpv_stabz_timer(A,Bc,J,Bd,param,T,d,opt,true);
end

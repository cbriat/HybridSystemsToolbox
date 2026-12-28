function [Kc,Kd,X,Uc,Ud,info] = ConstantDT_LPV_Stabilization(A,Bc,J,Bd,param,T,d,opt)
% Copyright (C)2026 Corentin Briat
% Code associated with the papers
%   "Stability analysis and control of a class of LPV systems with piecewise constant
%   parameters", Systems & Control Letters, 2015 (Theorem 10), and
%   "Stability analysis and stabilization of LPV systems with jumps and (piecewise)
%   differentiable parameters using continuous and sampled-data controllers",
%   Nonlinear Analysis: Hybrid Systems, 2021 (Theorem 17 for a constant dwell-time).
%
% Solves the state-feedback stabilization problem under a constant dwell-time
% constraint for the LPV system with jumps
%              dx/dt = A(tau,rho(t))*x + Bc(tau,rho(t))*uc,    t in (t_k, t_k+1]
%              x(t_k^+) = J(rho(t_k))*x(t_k) + Bd(rho(t_k))*ud(k)
% where t_k = k*T, using the timer-dependent gain-scheduled controller
%              uc(t_k+tau) = Kc(tau,rho(t_k+tau))*x(t_k+tau)
%              ud(k) = Kd(rho(t_k))*x(t_k)
%
% [Kc,Kd,X,Uc,Ud,info] = ConstantDT_LPV_Stabilization(A,Bc,J,Bd,param,T,d)
% [Kc,Kd,X,Uc,Ud,info] = ConstantDT_LPV_Stabilization(A,Bc,J,Bd,param,T,d,opt)
%
% The arguments and outputs are as in MinDT_LPV_Stabilization, with T the constant
% dwell-time value.

if(nargin<7)
    error('Argument missing');
end
if(nargin<8), opt = struct(); end

[Kc,Kd,X,Uc,Ud,info] = lpv_stabz_timer(A,Bc,J,Bd,param,T,d,opt,false);
end

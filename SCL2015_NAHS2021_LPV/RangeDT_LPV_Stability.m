function [P,P0,info] = RangeDT_LPV_Stability(A,J,param,Tmin,Tmax,d,opt)
% Copyright (C)2026 Corentin Briat
% Code associated with the paper "Stability analysis and stabilization of LPV systems
% with jumps and (piecewise) differentiable parameters using continuous and sampled-data
% controllers", Nonlinear Analysis: Hybrid Systems, 2021 (Theorem 19).
%
% Solves the stability analysis problem under a range dwell-time constraint for the
% LPV system with jumps
%              dx/dt = A(rho(t))*x,    t in (t_k, t_k+1]
%              x(t_k^+) = J(rho(t_k))*x(t_k)
% where t_k+1 - t_k lies in [Tmin, Tmax] and the parameter trajectory rho(t) may jump
% at the times t_k.
%
% [P,P0,info] = RangeDT_LPV_Stability(A,J,param,Tmin,Tmax,d)
% [P,P0,info] = RangeDT_LPV_Stability(A,J,param,Tmin,Tmax,d,opt)
%
%  - A and J are square matrices, numeric or polynomial in the parameters
%  - param, d and opt are as in MinDT_LPV_Stability
%  - Tmin and Tmax are the bounds on the dwell-time, 0 < Tmin <= Tmax
%  - P is the matrix P(s,rho), polynomial in s and the parameters, of the Lyapunov
%    function V = x'*P(T_k-tau,rho)*x, which depends on the time T_k-tau remaining
%    until the next jump. The timer variable s is the polynomial variable named tau.
%  - P0 = P(0,rho)
%  - info contains various information about the outcome of the solvers. The problem
%    is solved if info.problem == 0.

if(nargin<6)
    error('Argument missing');
end
if(nargin<7), opt = struct(); end

n = size(A,1);
if(size(A,2)~=n), error('The matrix A must be square'); end
if(any(size(J)~=[n n])), error('The matrix J must be square with the same dimension as A'); end
if((Tmin<=0)||(Tmax<Tmin)), error('Tmin and Tmax must satisfy 0 < Tmin <= Tmax'); end
if(isa(A,'polynomial') && any(strcmp(A.varname,'tau')))
    error('The matrix A cannot depend on the timer variable tau in the range dwell-time case');
end

S = lpv_setup(param);
[d,dg,eps,sopts] = lpv_common(d,opt,[{A,J} S.mu]);

%% Code start
pvar tau
xi = pvar('lpv_x');
I = eye(n);
rho = S.rho;

prog = sosprogram([tau;xi;rho;S.rhop]);

[prog,P] = sospolymatrixvar(prog,monomials([tau;rho],0:d),[n n],'symmetric');
P0 = subs(P,tau,0);
Pxip = subs(subs(P,tau,xi),rho,S.rhop);

% P(0,rho) is positive definite
prog = lpv_psd(prog,P0-eps*I,rho,S.g,S.h,dg);

% Flow condition over [0,Tmax]
fs = tau*(Tmax-tau);
for(j=1:length(S.mu))
    LMI1 = -diff(P,tau)+lpv_drho(P,S,S.mu{j})+A.'*P+P*A;
    prog = lpv_psd(prog,-LMI1,[tau;rho],[{fs} S.g],S.h,dg);
end

% Jump condition for all dwell-times xi in [Tmin,Tmax]
fxi = (xi-Tmin)*(Tmax-xi);
LMI2 = J.'*Pxip*J-P0+eps*I;
prog = lpv_psd(prog,-LMI2,[xi;rho;S.rhop],[{fxi} S.g S.gp],[S.h S.hp],dg);

[prog,info] = sossolve(prog,sopts);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

P = sosgetsol(prog,P);
P0 = subs(P,tau,0);

return

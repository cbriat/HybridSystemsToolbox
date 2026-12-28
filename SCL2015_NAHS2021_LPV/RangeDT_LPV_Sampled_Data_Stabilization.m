function [K,X,U,info] = RangeDT_LPV_Sampled_Data_Stabilization(A,B,param,Tmin,Tmax,d,opt)
% Copyright (C)2026 Corentin Briat
% Code associated with the paper "Stability analysis and stabilization of LPV systems
% with jumps and (piecewise) differentiable parameters using continuous and sampled-data
% controllers", Nonlinear Analysis: Hybrid Systems, 2021 (Theorem 20).
%
% Solves the sampled-data state-feedback stabilization problem for the LPV system
%              dx/dt = A(rho(t))*x + B(rho(t))*u
% with the gain-scheduled sampled-data controller
%              u(t_k+tau) = K1(rho(t_k))*x(t_k) + K2(rho(t_k))*u(t_k),  tau in (0,T_k]
% for all sequences of sampling instants with T_k = t_k+1 - t_k in [Tmin, Tmax]. The
% parameter trajectories are continuously differentiable (no parameter jumps).
%
% [K,X,U,info] = RangeDT_LPV_Sampled_Data_Stabilization(A,B,param,Tmin,Tmax,d)
% [K,X,U,info] = RangeDT_LPV_Sampled_Data_Stabilization(A,B,param,Tmin,Tmax,d,opt)
%
%  - A and B are matrices, numeric or polynomial in the parameters (not in the timer)
%  - param, d and opt are as in MinDT_LPV_Stability
%  - Tmin and Tmax are the bounds on the sampling period, 0 < Tmin <= Tmax
%  - K is a function handle: K(rho) = [K1(rho) K2(rho)] is the gain of the controller,
%    and u(t_k^+) = K(rho(t_k))*[x(t_k); u(t_k)]
%  - X is the polynomial matrix X(s,rho) of size n+m (the timer variable s is the
%    polynomial variable named tau), and U the polynomial matrix U(rho), with
%    K(rho) = U(rho)*inv(X(0,rho))
%  - info contains various information about the outcome of the solvers. The problem
%    is solved if info.problem == 0.

if(nargin<6)
    error('Argument missing');
end
if(nargin<7), opt = struct(); end

n = size(A,1);
if(size(A,2)~=n), error('The matrix A must be square'); end
if(size(B,1)~=n), error('The matrix B must have the same number of rows as A'); end
if((Tmin<=0)||(Tmax<Tmin)), error('Tmin and Tmax must satisfy 0 < Tmin <= Tmax'); end
for(M = {A,B})
    if(isa(M{1},'polynomial') && any(strcmp(M{1}.varname,'tau')))
        error('The matrices A and B cannot depend on the timer variable tau');
    end
end
m = size(B,2);
na = n+m;

S = lpv_setup(param);
[d,dg,eps,sopts] = lpv_common(d,opt,[{A,B} S.mu]);

%% Code start
pvar tau
xi = pvar('lpv_x');
I = eye(na);
rho = S.rho;

% Augmented system: the state is [x; u] and u is held between sampling instants
Aa = [A B; zeros(m,na)];
J0 = blkdiag(eye(n),zeros(m));
B0 = [zeros(n,m); eye(m)];

prog = sosprogram([tau;xi;rho]);

[prog,X] = sospolymatrixvar(prog,monomials([tau;rho],0:d),[na na],'symmetric');
[prog,U] = sospolymatrixvar(prog,monomials(rho,0:d),[m na]);
X0 = subs(X,tau,0);
Xxi = subs(X,tau,xi);

% X(0,rho) is positive definite
prog = lpv_psd(prog,X0-eps*I,rho,S.g,S.h,dg);

% Flow condition over [0,Tmax]
fs = tau*(Tmax-tau);
for(j=1:length(S.mu))
    LMI1 = diff(X,tau)-lpv_drho(X,S,S.mu{j})+Aa*X+X*Aa.';
    prog = lpv_psd(prog,-LMI1,[tau;rho],[{fs} S.g],S.h,dg);
end

% Sampling condition for all sampling periods xi in [Tmin,Tmax]
fxi = (xi-Tmin)*(Tmax-xi);
M = J0*X0+B0*U;
LMI2 = [-X0+eps*I M.';
        M -Xxi];prog = lpv_psd(prog,-LMI2,[xi;rho],[{fxi} S.g],S.h,dg);

[prog,info] = sossolve(prog,sopts);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

X = sosgetsol(prog,X);
U = sosgetsol(prog,U);

% Controller gain as a function of the parameter vector
names = [{'tau'}; S.names];
fX0 = lpv_polyfun(subs(X,tau,0),names);
fU = lpv_polyfun(U,names);
K = @(r) fU([0;r(:)])/fX0([0;r(:)]);

return

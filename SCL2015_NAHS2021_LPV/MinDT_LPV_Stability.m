function [P,PT,info] = MinDT_LPV_Stability(A,J,param,T,d,opt)
% Copyright (C)2026 Corentin Briat
% Code associated with the papers
%   "Stability analysis and stabilization of LPV systems with jumps and (piecewise)
%   differentiable parameters using continuous and sampled-data controllers",
%   Nonlinear Analysis: Hybrid Systems, 2021 (Theorem 5), and
%   "Stability analysis and control of a class of LPV systems with piecewise constant
%   parameters", Systems & Control Letters, 2015 (Theorem 2).
%
% Solves the stability analysis problem under a minimum dwell-time constraint for the
% LPV system with jumps
%              dx/dt = A(tau,rho(t))*x,    t in (t_k, t_k+1]
%              x(t_k^+) = J(rho(t_k))*x(t_k)
% where the parameter trajectory rho(t) may jump at the times t_k, t_k+1 - t_k >= T,
% and where tau = t - t_k is the time elapsed since the last jump.
%
% [P,PT,info] = MinDT_LPV_Stability(A,J,param,T,d)
% [P,PT,info] = MinDT_LPV_Stability(A,J,param,T,d,opt)
%
%  - A is a square matrix, numeric or polynomial in the parameters (pvar) and,
%    optionally, in the timer variable tau (pvar tau). For tau >= T, A(T,rho) is used.
%  - J is a square matrix, numeric or polynomial in the parameters. Use J = eye(n)
%    for an LPV system without state jumps (parameter discontinuities only).
%  - param describes the parameters, see below
%  - T is the minimum dwell-time value
%  - d is the degree of the polynomial variables
%  - opt (optional) is a structure with the fields
%       eps    margin in the strict inequalities (default 1e-3)
%       dmult  degree of the multipliers (default: the even integer >= d)
%       solver SDP solver passed to sossolve (default: the SOSTOOLS default)
%  - P is the timer- and parameter-dependent matrix P(tau,rho) of the Lyapunov function
%    V = x'*P(min(tau,T),rho)*x, a polynomial matrix in tau and the parameters
%  - PT = P(T,rho)
%  - info contains various information about the outcome of the solvers such as
%    (in)feasibility certificates. The problem is solved if info.problem == 0.
%
% The structure param contains the fields
%    vars          column vector of the parameter variables, created with pvar
%    box           N x 2 matrix [lower upper] of bounds on the parameters
%    ineq, eq      cell arrays of polynomials g(rho) >= 0 and h(rho) = 0 that define
%                  the parameter set, in addition to or instead of box
%    rate          N x 2 matrix [lower upper] of bounds on the parameter derivatives
%    ratevertices  cell array of N x 1 vectors, possibly polynomial in the parameters,
%                  whose convex hull contains the parameter derivative
% When neither rate nor ratevertices is given, the parameters are piecewise constant
% (Systems & Control Letters, 2015).

if(nargin<5)
    error('Argument missing');
end
if(nargin<6), opt = struct(); end

n = size(A,1);
if(size(A,2)~=n), error('The matrix A must be square'); end
if(any(size(J)~=[n n])), error('The matrix J must be square with the same dimension as A'); end
if(T<=0), error('T must be a positive number'); end

S = lpv_setup(param);
[d,dg,eps,sopts] = lpv_common(d,opt,[{A,J} S.mu]);

%% Code start
pvar tau
I = eye(n);
rho = S.rho;

prog = sosprogram([tau;rho;S.rhop]);

[prog,P] = sospolymatrixvar(prog,monomials([tau;rho],0:d),[n n],'symmetric');
PT = subs(P,tau,T);
P0p = subs(subs(P,tau,0),rho,S.rhop);

AT = A;
if(isa(A,'polynomial')), AT = subs(A,tau,T); end
JT = J;

% P(T,rho) is positive definite
prog = lpv_psd(prog,PT-eps*I,rho,S.g,S.h,dg);

ftau = tau*(T-tau);
for(j=1:length(S.mu))
    mu = S.mu{j};
    % Flow condition over [0,T]
    LMI1 = diff(P,tau)+lpv_drho(P,S,mu)+A.'*P+P*A+eps*I;
    prog = lpv_psd(prog,-LMI1,[tau;rho],[{ftau} S.g],S.h,dg);
    % Flow condition for tau >= T
    LMI2 = lpv_drho(PT,S,mu)+AT.'*PT+PT*AT+eps*I;
    prog = lpv_psd(prog,-LMI2,rho,S.g,S.h,dg);
end

% Jump condition
LMI3 = JT.'*P0p*JT-PT;
prog = lpv_psd(prog,-LMI3,[rho;S.rhop],[S.g S.gp],[S.h S.hp],dg);

[prog,info] = sossolve(prog,sopts);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

P = sosgetsol(prog,P);
PT = subs(P,tau,T);

return

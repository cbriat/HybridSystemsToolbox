function [Kc,Kd,Q,Y,Uc,Ud,info] = MinDT_LPV_Stabilization_TimerIndependent(A,Bc,J,Bd,param,T,d,opt)
% Copyright (C)2026 Corentin Briat
% Code associated with the paper "Stability analysis and stabilization of LPV systems
% with jumps and (piecewise) differentiable parameters using continuous and sampled-data
% controllers", Nonlinear Analysis: Hybrid Systems, 2021 (Theorem 18).
%
% Solves the state-feedback stabilization problem under a minimum dwell-time
% constraint for the LPV system with jumps
%              dx/dt = A(tau,rho(t))*x + Bc(tau,rho(t))*uc,    t in (t_k, t_k+1]
%              x(t_k^+) = J(rho(t_k))*x(t_k) + Bd(rho(t_k))*ud(k)
% where t_k+1 - t_k >= T, using the timer-independent gain-scheduled controller
%              uc(t) = Kc(rho(t))*x(t),    ud(k) = Kd(rho(t_k))*x(t_k)
% The conditions use a constant slack variable Y and are more conservative than those
% of MinDT_LPV_Stabilization, but the controller does not need the timer.
%
% [Kc,Kd,Q,Y,Uc,Ud,info] = MinDT_LPV_Stabilization_TimerIndependent(A,Bc,J,Bd,param,T,d)
% [Kc,Kd,Q,Y,Uc,Ud,info] = MinDT_LPV_Stabilization_TimerIndependent(A,Bc,J,Bd,param,T,d,opt)
%
%  - The arguments are as in MinDT_LPV_Stabilization
%  - Kc is a function handle: Kc(rho) is the continuous-time gain
%  - Kd is a function handle: Kd(rho) is the discrete-time gain ([] when Bd = [])
%  - Q is the polynomial matrix Q(tau,rho) = Y'*P(tau,rho)*Y, where P defines the
%    Lyapunov function V = x'*P(min(tau,T),rho)*x
%  - Y is the slack matrix, and Kc(rho) = Uc(rho)*inv(Y), Kd(rho) = Ud(rho)*inv(Y)
%  - info contains various information about the outcome of the solvers. The problem
%    is solved if info.problem == 0.

if(nargin<7)
    error('Argument missing');
end
if(nargin<8), opt = struct(); end

n = size(A,1);
if(size(A,2)~=n), error('The matrix A must be square'); end
if(size(Bc,1)~=n), error('The matrix Bc must have the same number of rows as A'); end
if(any(size(J)~=[n n])), error('The matrix J must be square with the same dimension as A'); end
if(~isempty(Bd) && size(Bd,1)~=n), error('The matrix Bd must have the same number of rows as A'); end
if(T<=0), error('T must be a positive number'); end
mc = size(Bc,2);
md = size(Bd,2);

S = lpv_setup(param);
[d,dg,eps,sopts] = lpv_common(d,opt,[{A,Bc,J,Bd} S.mu]);

%% Code start
pvar tau
I = eye(n);
rho = S.rho;

prog = sosprogram([tau;rho;S.rhop]);

[prog,Q] = sospolymatrixvar(prog,monomials([tau;rho],0:d),[n n],'symmetric');
[prog,Y] = sospolymatrixvar(prog,monomials(rho,0),[n n]);
[prog,Uc] = sospolymatrixvar(prog,monomials(rho,0:d),[mc n]);
if(md>0)
    [prog,Ud] = sospolymatrixvar(prog,monomials(rho,0:d),[md n]);
else
    Ud = zeros(0,n);
end
QT = subs(Q,tau,T);
Q0p = subs(subs(Q,tau,0),rho,S.rhop);

AT = A; BcT = Bc;
if(isa(A,'polynomial')), AT = subs(A,tau,T); end
if(isa(Bc,'polynomial')), BcT = subs(Bc,tau,T); end

% Q(T,rho) is positive definite
prog = lpv_psd(prog,QT-eps*I,rho,S.g,S.h,dg);

ftau = tau*(T-tau);
for(j=1:length(S.mu))
    mu = S.mu{j};
    % Flow condition over [0,T]
    M = A*Y+Bc*Uc;
    LMI1 = [-(Y+Y.') M-Y.'+Q;
            (M-Y.'+Q).' diff(Q,tau)+lpv_drho(Q,S,mu)+M+M.'+eps*I];
    prog = lpv_psd(prog,-LMI1,[tau;rho],[{ftau} S.g],S.h,dg);
    % Flow condition for tau >= T
    M = AT*Y+BcT*Uc;
    LMI2 = [-(Y+Y.') M-Y.'+QT;
            (M-Y.'+QT).' lpv_drho(QT,S,mu)+M+M.'+eps*I];
    prog = lpv_psd(prog,-LMI2,rho,S.g,S.h,dg);
end

% Jump condition
isI = isnumeric(J) && isequal(J,eye(n));
if(isI && md==0)
    % No state jump: Q(0,rho+) <= Q(T,rho)
    LMI3 = Q0p-QT;
else
    M = J*Y;
    if(md>0), M = M+Bd*Ud; end
    LMI3 = [Q0p-(Y+Y.') M-Y.';
            (M-Y.').' -QT+M+M.'];
end
prog = lpv_psd(prog,-LMI3,[rho;S.rhop],[S.g S.gp],[S.h S.hp],dg);

[prog,info] = sossolve(prog,sopts);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

Q = sosgetsol(prog,Q);
Y = double(sosgetsol(prog,Y));
Uc = sosgetsol(prog,Uc);
if(md>0), Ud = sosgetsol(prog,Ud); end

% Controller gains as functions of the parameter vector
fU = lpv_polyfun(Uc,S.names);
Kc = @(r) fU(r(:))/Y;
if(md>0)
    fUd = lpv_polyfun(Ud,S.names);
    Kd = @(r) fUd(r(:))/Y;
else
    Kd = [];
end

return

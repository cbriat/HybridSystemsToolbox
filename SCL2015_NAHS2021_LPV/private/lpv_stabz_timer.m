function [Kc,Kd,X,Uc,Ud,info] = lpv_stabz_timer(A,Bc,J,Bd,param,T,d,opt,mindt)
% LPV_STABZ_TIMER  Common code of ConstantDT_LPV_Stabilization (mindt = false) and
% MinDT_LPV_Stabilization (mindt = true): design of a timer-dependent gain-scheduled
% state-feedback controller, Theorem 17 of Nonlinear Analysis: Hybrid Systems, 2021,
% and Theorems 10 and 11 of Systems & Control Letters, 2015.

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

pvar tau
I = eye(n);
rho = S.rho;

prog = sosprogram([tau;rho;S.rhop]);

Z = monomials([tau;rho],0:d);
[prog,X] = sospolymatrixvar(prog,Z,[n n],'symmetric');
[prog,Uc] = sospolymatrixvar(prog,Z,[mc n]);
if(md>0)
    [prog,Ud] = sospolymatrixvar(prog,monomials(rho,0:d),[md n]);
else
    Ud = zeros(0,n);
end
XT = subs(X,tau,T);
UcT = subs(Uc,tau,T);
X0p = subs(subs(X,tau,0),rho,S.rhop);

AT = A; BcT = Bc;
if(isa(A,'polynomial')), AT = subs(A,tau,T); end
if(isa(Bc,'polynomial')), BcT = subs(Bc,tau,T); end

% X(T,rho) is positive definite
prog = lpv_psd(prog,XT-eps*I,rho,S.g,S.h,dg);

ftau = tau*(T-tau);
for(j=1:length(S.mu))
    mu = S.mu{j};
    % Flow condition over [0,T]
    M = A*X+Bc*Uc;
    LMI1 = -diff(X,tau)-lpv_drho(X,S,mu)+M+M.';
    if(mindt), LMI1 = LMI1+eps*I; end
    prog = lpv_psd(prog,-LMI1,[tau;rho],[{ftau} S.g],S.h,dg);
    if(mindt)
        % Flow condition for tau >= T
        M = AT*XT+BcT*UcT;
        LMI2 = -lpv_drho(XT,S,mu)+M+M.'+eps*I;
        prog = lpv_psd(prog,-LMI2,rho,S.g,S.h,dg);
    end
end

% Jump condition
isI = isnumeric(J) && isequal(J,eye(n));
if(isI && md==0)
    % No state jump: X(T,rho) <= X(0,rho+)
    LMI3 = XT-X0p;
    if(~mindt), LMI3 = LMI3+eps*I; end
else
    M = J*XT;
    if(md>0), M = M+Bd*Ud; end
    LMI3 = [-X0p M; M.' -XT];
    if(~mindt), LMI3 = LMI3+eps*eye(2*n); end
end
prog = lpv_psd(prog,-LMI3,[rho;S.rhop],[S.g S.gp],[S.h S.hp],dg);

[prog,info] = sossolve(prog,sopts);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

X = sosgetsol(prog,X);
Uc = sosgetsol(prog,Uc);
if(md>0), Ud = sosgetsol(prog,Ud); end

% Controller gains as functions of the timer and of the parameter vector
names = [{'tau'}; S.names];
fX = lpv_polyfun(X,names);
fU = lpv_polyfun(Uc,names);
if(mindt)
    Kc = @(t,r) fU([min(t,T);r(:)])/fX([min(t,T);r(:)]);
else
    Kc = @(t,r) fU([t;r(:)])/fX([t;r(:)]);
end
if(md>0)
    fUd = lpv_polyfun(Ud,names);
    Kd = @(r) fUd([T;r(:)])/fX([T;r(:)]);
else
    Kd = [];
end
end

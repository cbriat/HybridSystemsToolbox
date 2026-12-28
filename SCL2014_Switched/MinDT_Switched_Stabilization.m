function [K,R,P,info] = MinDT_Switched_Stabilization(A,B,T,d)
% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust
% stabilization of uncertain switched systems with guaranteed minimum and
% mode-dependent dwell-time", Systems & Control Letters, 2015
%
% Solves the stability ananalysis problem under a maximum dwell-time
% constraint for the switched system
%              dx/dt = A{sigma}*x+B{sigma}*u
%
%   [K,R,P,info] = MinDT_Impulsive_Stabilization(A,Bc,J,Bd,T,d)
%
%  - T is the minimum dwell-time value
%  - d is the degree of polynomial variables
%  - K is the continuous-time gain; i.e. u=K*x
%  - R is the clock-dependent matrix R(tau) of the clock-dependent
%    quadratic Lyapunov function V=x'*R(tau)*x
%  - P=inv(R(T)) is the matrix of the associated discrete-time Lyapunov
%    function Vd = x'*P*x
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates

n = size(A{1},1);
N = size(A,2);
for(i=1:N)
    m(i) = size(B{i},2);
end

eps = 1e-4;
I = eye(n);

pvar tau
prog = sosprogram(tau);
Zd = monomials(tau,0:d);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end
Zgd = monomials(tau,0:dg);

for(i=1:N)
    [prog,R{i}] = sospolymatrixvar(prog,Zd,[n,n],'symmetric'); 
    
    R0{i} = subs(R{i},tau,0);
    RT{i} = subs(R{i},tau,T);
        
    prog = sosmatrixineq(prog,RT{i}-eps*I,'quadraticMineq');
end

for(i=1:N)   
    [prog, G1{i}] = sospolymatrixvar(prog,Zgd,[n n],'symmetric');
    
    [prog, Y{i}] = sospolymatrixvar(prog,Zd,[m(i) n]);    
    
    LMI1 = -diff(R{i},tau)+A{i}*R{i}+R{i}*A{i}'+B{i}*Y{i}+Y{i}.'*B{i}'+eps*I;       
    prog = sosmatrixineq(prog,G1{i},'quadraticMineq');   
    prog = sosmatrixineq(prog,-LMI1-G1{i}*tau*(T-tau),'quadraticMineq');
    
    YT{i} = subs(Y{i},tau,T);
    LMI3 = A{i}*RT{i}+RT{i}*A{i}'+B{i}*YT{i}+(B{i}*YT{i}).'+eps*I;
    
    for(j=1:N)
        if(i~=j)            
            LMI2 = RT{j}-R0{i}+eps*I;
            prog = sosmatrixineq(prog,-LMI2,'quadraticMineq');
        end        
    end            
end

[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

for(i=1:N)
    Rt{i} = sosgetsol(prog,R{i});
    temp{i} = p2s(Rt{i});
end
clear R
R = temp;

for(i=1:N)
    P{i} = inv(double(subs(R{i},'tau',T)));
    K{i} = p2s(sosgetsol(prog,Y{i}))*inv(R{i});    
end

return


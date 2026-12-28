function [R,P,info] = MinDT_Switched_Stability(A,T,d)
% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust
% stabilization of uncertain switched systems with guaranteed minimum and
% mode-dependent dwell-time", Systems & Control Letters, 2015
%
% Solves the stability ananalysis problem under a minimum dwell-time 
% constraint for the switched system
%              dx/dt = A{sigma(t)}*x
%
% [Kc,Kd,prog,info] = MinDT_Impulsive_Stability(A,T,d)
%
%  - T is the minimum dwell-time value
%  - d is the degree of polynomial variables
%  - R{i} is the clock-dependent matrix R(tau) of the clock-dependent
%    quadratic Lyapunov function V=x'*R(tau)*x
%  - P{i} = R{i}(T) is the matrix of the associated discrete-time Lyapunov
%    function Vd = x'*P{sigma}*x
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates

% if(nargin<4)
%     error('Argument missing');
% else if((size(A,1)~=size(A,2))||(isreal(A)~=1))
%         error('The matrix A must be real square matrix');
%     else if((size(J,1)~=size(J,2))||(isreal(J)~=1))
%             error('The matrix J must be square');
%         else if(T<=0)
%                 error('T must be a positive number')
%             else if(round(d)~=d)
%                     error('d must be a positive integer')
%                 end
%             end
%         end
%     end
% end
    
n = size(A{1},1);
N = size(A,2);

eps = 1e-4;
I = eye(n);

pvar tau
prog = sosprogram(tau);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end

for(i=1:N)
    [prog,R{i}] = sospolymatrixvar(prog,monomials(tau,0:d),[n,n],'symmetric');
    R0{i} = subs(R{i},tau,0);
    RT{i} = subs(R{i},tau,T);
    prog = sosmatrixineq(prog,RT{i}-eps*I,'quadraticMineq');
end

for(i=1:N)    
    [prog, G1{i}] = sospolymatrixvar(prog,monomials(tau,0:dg),[n n],'symmetric');
    prog = sosmatrixineq(prog,G1{i},'quadraticMineq');
    
    LMI1 = diff(R{i},tau)+A{i}'*R{i}+R{i}*A{i}+eps*eye(n);
    prog = sosmatrixineq(prog,-LMI1-G1{i}*tau*(T-tau),'quadraticMineq');
     
    LMI3 = A{i}'*RT{i}+RT{i}*A{i}+eps*I;
    prog = sosmatrixineq(prog,-LMI3,'quadraticMineq');
    
    for(j=1:N)
       if(i~=j)
          LMI2 = R0{j}-RT{i}+eps*I; 
          prog = sosmatrixineq(prog,-LMI2,'quadraticMineq');
       end
    end
end

[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

for(i=1:N)
    R{i} = sosgetsol(prog,R{i});
    P{i} = double(subs(R{i},tau,T));
end

return


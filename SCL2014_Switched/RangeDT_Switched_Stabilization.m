function [K,R,P,info] = RangeDT_Switched_Stabilization(A,B,Tmin,Tmax,d)
% Code associated with the paper "Convex conditions for robust
% stabilization of uncertain switched systems with guaranteed minimum and
% mode-dependent dwell-time", Systems & Control Letters, 2015
%
% Solves the stability ananalysis problem under a maximum dwell-time
% constraint for the switched system
%              dx/dt = A{sigma}*x+B{sigma}*u
%
% [K,R,P,info] = RangeDT_Switched_Stabilization(A,B,Tmin,Tmax,d)
%
%  - Tmin = [Tmin(1) ... Tmin(N)] is the lower bound for the dwell-time
%    values for each subsystem
%  - Tmax = [Tmax(1) ... Tmax(N)] is the uppser bound for the dwell-time
%    values for each subsystem
%  - d is the degree of polynomial variables
%  - R{i} is the clock-dependent matrix S(tau) of the clock-dependent
%    quadratic Lyapunov function V=x'*S(tau)*x
%  - P{i}=R{i}(0) is the matrix of the associated discrete-time Lyapunov
%    function Vd = z'*P*z for the system z^+=expm(A*theta)*J*z for all
%    T(1) <= theta <= T(2)
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates and the number of primal and dual
%    variables

% if(nargin<4)
%     error('Argument missing');
% else if((size(A,1)~=size(A,2))||(isreal(A)~=1))
%         error('The matrix A must be real square matrix');
%     else if((size(J,1)~=size(J,2))||(isreal(J)~=1))
%             error('The matrix J must be square');
%         else if((T(1)<=0)||(T(2)<=0)||(T(2)<T(1)))
%                 error('T(1) and T(2) must be positive real numbers satisfying eps < T(1) <= T(2)')
%             else if((round(d)~=d)||d<=0)
%                     error('d must be a positive integer')
%                 end
%             end
%         end
%     end
% end

n = size(A{1},1);
N = size(A,2);
for(i=1:N)
    m(i) = size(B{i},2);
end
%% SOS PROGRAM

eps = 1e-4;
I = eye(n);

pvar x1 x2; % x1 = tau, x2 = theta
x = [x1, x2];
prog = sosprogram(x);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end

for(i=1:N)
    [prog,R{i}] = sospolymatrixvar(prog,monomials(x1,0:d),[n,n],'symmetric');
    R0{i} = subs(R{i},x1,0);
    %     RT{i} = subs(R{i},tau,x2);
    prog = sosmatrixineq(prog,R0{i}-eps*I,'quadraticMineq');
    
    [prog, Y{i}] = sospolymatrixvar(prog,monomials(x1,0:d),[m(i) n]);
        
    if(Tmin(i)==Tmax(i))
        gtau(i) = x1*(Tmin(i)-x1);
        [prog, G1{i}] = sospolymatrixvar(prog,monomials(x1,0:dg),[n n],'symmetric');
        prog = sosmatrixineq(prog,G1{i},'quadraticMineq');
    
        LMI1 = diff(R{i},x1)+R{i}*A{i}.'+A{i}*R{i}+B{i}*Y{i}+(B{i}*Y{i}).'+eps*eye(n);
        prog = sosmatrixineq(prog,-LMI1-G1{i}*gtau(i),'quadraticMineq');        
        
        RT{i} = subs(R{i},x1,Tmin(i));        
        % Helps to ensure that R{i} is invertible
        prog = sosmatrixineq(prog,RT{i}-eps*I,'quadraticMineq');
        
    else if(Tmax(i)~=Inf)
            gtau(i) = x1*(Tmax(i)-x1);
            [prog, G1{i}] = sospolymatrixvar(prog,monomials(x1,0:dg),[n n],'symmetric');
            prog = sosmatrixineq(prog,G1{i},'quadraticMineq');
        
            LMI1 = diff(R{i},x1)+R{i}*A{i}.'+A{i}*R{i}+B{i}*Y{i}+(B{i}*Y{i}).'+eps*eye(n);
            prog = sosmatrixineq(prog,-LMI1-G1{i}*gtau(i),'quadraticMineq');
            
            Rtheta{i} = subs(R{i},x1,x2);            
            gtheta(i) = (Tmax(i)-x2)*(x2-Tmin(i));
            
            % Helps to ensure that R{i} is invertible
            prog = sosmatrixineq(prog,subs(Rtheta{i},x2,Tmax(i))-eps*I,'quadraticMineq');             
        else
            gtau(i) = x1*(Tmin(i)-x1);
            [prog, G1{i}] = sospolymatrixvar(prog,monomials(x1,0:dg),[n n],'symmetric');
            prog = sosmatrixineq(prog,G1{i},'quadraticMineq');
    
            LMI1 = diff(R{i},x1)+R{i}*A{i}.'+A{i}*R{i}+B{i}*Y{i}+(B{i}*Y{i}).'+eps*eye(n);
            prog = sosmatrixineq(prog,-LMI1-G1{i}*gtau(i),'quadraticMineq');
            
            RT{i} = subs(R{i},x1,Tmin(i));
            % Helps to ensure that R{i} is invertible
            prog = sosmatrixineq(prog,RT{i}-eps*I,'quadraticMineq');
            
            
            Y0{i} = subs(Y{i},x1,0);
            LMI3 = A{i}*R0{i}+R0{i}*A{i}.'+B{i}*Y0{i}+(B{i}*Y0{i}).'+eps*I;
            prog = sosmatrixineq(prog,-LMI3,'quadraticMineq');
        end
    end
end


for(i=1:N)
    for(j=1:N)
        if(i~=j)
            if(Tmin(i)==Tmax(i))                  
                LMI2 = R0{j}-RT{i}+eps*I;
                prog = sosmatrixineq(prog,-LMI2,'quadraticMineq'); % DT Condition
%                 [i j]
            else if(Tmax(i)~=Inf)    
                    [prog, G2{i,j}] = sospolymatrixvar(prog,monomials(x2,0:dg),[n,n],'symmetric');
                    prog = sosmatrixineq(prog,G2{i,j},'quadraticMineq');                    
                    
                    LMI2 = R0{j}-Rtheta{i}+eps*I;
                    prog = sosmatrixineq(prog,-LMI2-G2{i,j}*gtheta(i),'quadraticMineq'); % DT Condition
                else                    
                    LMI2 = R0{j}-RT{i}+eps*I;
                    prog = sosmatrixineq(prog,-LMI2,'quadraticMineq'); % DT Condition
                                       
                end
            end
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

syms tau
for(i=1:N)    
    R{i} = subs(R{i},'x1',tau);
%     subs(R{i},tau,0)
    P{i} = inv(double(subs(R{i},tau,0)));
    K{i} = subs(p2s(sosgetsol(prog,Y{i})),'x1',tau)*inv(R{i});
end

return
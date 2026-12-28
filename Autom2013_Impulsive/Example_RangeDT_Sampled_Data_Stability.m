clear all 
close all
clc
echo on;

%% Matrices of the sampled-data system
A = [0 1;
     0 -0.1];

Ad = [0;0.1]*[-3.75 -11.5];
n = size(A,1);

% Degree of the polynonmial variables in the SOS program
d = 6;

% Tentative range dwell-time
T(1) = 1e-3;
T(2) = 1.72; % close to the maximal sampling period (about 1.729) of this closed loop

echo off
disp('Press any key to solve for the SOS conditions.')
pause
% We solve the conditions
[R,P,info] = RangeDT_Sampled_Data_Stability(A,Ad,T,d);


disp('The problem has been solved sucessfully if info.pinf==0, info.dinf==0 and info.numerr==0.');
if(info.problem~=0)
   error('The problem has not been properly solved.'); 
end
disp('Press any key to verify the discrete-time condition with the obtained Lyapunov matrix');
pause


Z = [A Ad;zeros(n,2*n)];
syms theta
% Transition matrix of the state between two consecutive sampling instants
Phi = [eye(n) zeros(n)]*expm(Z*theta)*[eye(n);eye(n)];
% Lyapunov matrix restricted to the sampling instants. The function factors
% Ad = Bd*Cd and uses the augmented state [x; Cd*x(t_k)], equal to [x; Cd*x]
% at the sampling instants.
[Ud,Sd,Vd] = svd(Ad);
md = rank(Ad);
Cd = sqrtm(Sd(1:md,1:md))*Vd(:,1:md)';
Pr = [eye(n);Cd]'*P*[eye(n);Cd];
% We normalize the matrix to get a reasonable magnitude
Pr = Pr/norm(Pr);

maxvp = -Inf;
st = (T(2)-T(1))/201;
Tt = [T(1):st:T(2)];
M = inline(Phi);
for(i=1:length(Tt))
    vp(:,i) = eig(M(Tt(i))'*Pr*M(Tt(i))-Pr);
    maxvp = max([maxvp vp(:,i).']);
end

% We now double-check and verify that the associated discrete stability condition is satisfied
disp('***************************************************')
disp('The discrete-time LMI Phi(theta)''*P*Phi(theta)-P gives')
disp(vpa(Phi.'*Pr*Phi-Pr,3))
disp('and the maximum of its eigenvalues for all theta is')
disp(maxvp)
disp('***************************************************')

disp('Press any key to simulate the system');
pause 
seqT = (T(2)-T(1))*rand(1,30)+T(1);
x0 = [-5 5];
options.domain = T(2);

Aa = [A Ad;
      zeros(n,2*n)];
Ja = [eye(n) zeros(n);
      eye(n) zeros(n)];
      
[t,x,hf,hl] = SimImpSyst(Aa,Ja,[x0 x0],seqT,options);
% 
% 
% 
% maxvp = -Inf;
% st = (T(2)-T(1))/201;
% Tt = [T(1):st:T(2)];
% for(i=1:length(Tt))
%     vp(:,i) = eig(J'*expm(A'*Tt(i))*P*expm(A*Tt(i))*J-P);
%     maxvp = max([maxvp vp(:,i).']);
% end
% disp(maxvp);
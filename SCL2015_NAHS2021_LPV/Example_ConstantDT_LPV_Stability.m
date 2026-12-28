clear all
close all
clc
echo on;

% Example 8 of the Systems & Control Letters paper with a constant dwell-time: the
% parameter rho(t) is piecewise constant and changes value every T units of time.

pvar rho tau     % parameter and timer variables

%% Matrices of the LPV system
A = [0 1;
     -2-rho -1];
J = eye(2);      % the state does not jump, only the parameter does

%% Parameters
param.vars = rho;
param.box = [0 5];      % rho(t) in [0,5], piecewise constant (no rate given)

% Degree of the polynomial variables in the SOS program
d = 4;

% Tentative constant dwell-time
T = 0.13;

opt.eps = 1e-2;
echo off

disp('Press any key to solve for the SOS conditions.')
pause
% We solve the conditions
[P,PT,info] = ConstantDT_LPV_Stability(A,J,param,T,d,opt);

disp('The problem has been solved sucessfully if info.pinf==0, info.dinf==0 and info.numerr==0.');
if(info.problem~=0)
   error('The problem has not been properly solved.');
end
disp('Press any key to verify the conditions on a grid of parameter and timer values');
pause

% We now double-check the conditions on a grid
dPtau = diff(P,tau);
rg = linspace(param.box(1),param.box(2),26);
tg = linspace(0,T,11);
min0 = Inf; max1 = -Inf; max3 = -Inf;
for(r = rg)
    Ar = double(subs(A,rho,r));
    PTr = double(subs(PT,rho,r));
    min0 = min(min0,min(eig(PTr)));
    for(s = tg)
        Ps = double(subs(P,[tau;rho],[s;r]));
        L = double(subs(dPtau,[tau;rho],[s;r]))+Ar'*Ps+Ps*Ar;
        max1 = max(max1,max(eig(L)));
    end
    for(rp = rg)
        P0p = double(subs(P,[tau;rho],[0;rp]));
        max3 = max(max3,max(eig(J'*P0p*J-PTr)));
    end
end
disp('***************************************************')
disp('The minimum eigenvalue (must be positive) of P(T,rho) is')
disp(min0)
disp('The maximum eigenvalue (must be nonpositive) of the flow condition for tau in [0,T] is')
disp(max1)
disp('The maximum eigenvalue (must be negative) of the jump condition J''*P(0,rho+)*J-P(T,rho) is')
disp(max3)
disp('***************************************************')

disp('Press any key to simulate the system');
pause

% Piecewise constant parameter, new random value every T units of time
N = 60;
seqT = T*ones(1,N);
rhov = param.box(2)*rand(1,N);
rhof = @(t,k) rhov(k);
Af = @(s,r) [0 1; -2-r -1];
Jf = @(r) J;
x0 = [-1 1];
[t,x,rhot] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT);

clear all
close all
clc
echo on;

% Range dwell-time stability (Theorem 19 of the Nonlinear Analysis: Hybrid Systems
% paper) of an impulsive LPV system. The flow is unstable and the jumps are unstable
% too, so the dwell-times must stay in a range. This illustrative example extends the
% example Example_RangeDT_Impulsive_Stability of the folder Autom2013_Impulsive.

pvar rho tau     % parameter and timer variables

%% Matrices of the LPV system
A = [-1 0.1;
     0 1.2+0.1*rho];
J = blkdiag(1.2,0.5);

%% Parameters
param.vars = rho;
param.box = [0 1];        % rho(t) in [0,1]
param.rate = 0.5*[-1 1];  % |d rho/dt| <= 0.5 between the jumps

% Degree of the polynomial variables in the SOS program
d = 4;

% Range of dwell-times
Tmin = 0.2;
Tmax = 0.5;
echo off

disp('Press any key to solve for the SOS conditions.')
pause
% We solve the conditions
[P,P0,info] = RangeDT_LPV_Stability(A,J,param,Tmin,Tmax,d);

disp('The problem has been solved sucessfully if info.pinf==0, info.dinf==0 and info.numerr==0.');
if(info.problem~=0)
   error('The problem has not been properly solved.');
end
disp('Press any key to verify the conditions on a grid of parameter and timer values');
pause

% We now double-check the conditions on a grid. P depends on the time s remaining
% until the next jump, represented by the polynomial variable tau.
dPs = diff(P,tau);
dPrho = diff(P,rho);
rg = linspace(param.box(1),param.box(2),21);
sg = linspace(0,Tmax,11);
xg = linspace(Tmin,Tmax,7);
min0 = Inf; max1 = -Inf; max3 = -Inf;
for(r = rg)
    Ar = double(subs(A,rho,r));
    P0r = double(subs(P0,rho,r));
    min0 = min(min0,min(eig(P0r)));
    for(mu = param.rate)
        for(s = sg)
            Ps = double(subs(P,[tau;rho],[s;r]));
            L = -double(subs(dPs,[tau;rho],[s;r]))+double(subs(dPrho,[tau;rho],[s;r]))*mu+Ar'*Ps+Ps*Ar;
            max1 = max(max1,max(eig(L)));
        end
    end
    for(rp = rg)
        for(xi = xg)
            Pxp = double(subs(P,[tau;rho],[xi;rp]));
            max3 = max(max3,max(eig(J'*Pxp*J-P0r)));
        end
    end
end
disp('***************************************************')
disp('The minimum eigenvalue (must be positive) of P(0,rho) is')
disp(min0)
disp('The maximum eigenvalue (must be nonpositive) of the flow condition is')
disp(max1)
disp('The maximum eigenvalue (must be negative) of the jump condition J''*P(xi,rho+)*J-P(0,rho) is')
disp(max3)
disp('***************************************************')

disp('Press any key to simulate the system');
pause

% Dwell-times drawn in [Tmin,Tmax], smooth parameter with |d rho/dt| <= 0.5 between
% jumps and a new random phase at each jump
N = 40;
seqT = Tmin+(Tmax-Tmin)*rand(1,N);
phi = 2*pi*rand(1,N);
rhof = @(t,k) (1+sin(t+phi(k)))/2;
Af = @(s,r) [-1 0.1; 0 1.2+0.1*r];
Jf = @(r) J;
x0 = [-1 1];
[t,x,rhot] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT);

clear all
close all
clc
echo on;

% Example 15 of the Nonlinear Analysis: Hybrid Systems paper (Example 9 of the
% Systems & Control Letters paper), from F. Wu's PhD thesis (1995). The parameter
% vector rho = (cos(beta), sin(beta)) lies on the unit circle and the angle beta(t)
% varies with a bounded rate |d beta/dt| <= nu between jumps.
%
% Note: the matrix printed in both papers contains typos. The matrix below is the one
% used to compute the published results: entries (3,1) and (4,1) are -5*v*rho/4 and
% entry (4,2) is -v*(rho1+2*rho2). The published minimum dwell-times are 2.7282
% (nu = 0), 2.9494 (nu = 0.1) and 3.5578 (nu = 0.3) with d = 2.

pvar r1 r2 tau   % parameter and timer variables

%% Matrices of the LPV system
v = 15/4;
Au = [3/4 2;
      0 1/2];
Pp = [r1 r2;
      -r2 r1];
A = [Au Pp;
     v*Pp.'*(-eye(2)/2-Au) -v*eye(2)];
J = eye(4);

%% Parameters: unit circle, d rho/dt = d beta/dt * (-rho2, rho1)
nu = 0.3;
param.vars = [r1;r2];
param.eq = {r1^2+r2^2-1};
param.ratevertices = {nu*[-r2;r1], -nu*[-r2;r1]};

% Degree of the polynomial variables in the SOS program
d = 2;

% Tentative minimum dwell-time
T = 3.6;

opt.eps = 1e-2;
echo off

disp('Press any key to solve for the SOS conditions.')
pause
% We solve the conditions
[P,PT,info] = MinDT_LPV_Stability(A,J,param,T,d,opt);

disp('The problem has been solved sucessfully if info.pinf==0, info.dinf==0 and info.numerr==0.');
if(info.problem~=0)
   error('The problem has not been properly solved.');
end
disp('Press any key to verify the conditions on a grid of parameter and timer values');
pause

% We now double-check the conditions on a grid of angles
dPtau = diff(P,tau);
dP1 = diff(P,r1);
dP2 = diff(P,r2);
bg = linspace(-pi,pi,41);
tg = linspace(0,T,9);
min0 = Inf; max1 = -Inf; max2 = -Inf; max3 = -Inf;
for(b = bg)
    r = [cos(b); sin(b)];
    Ar = double(subs(A,[r1;r2],r));
    PTr = double(subs(PT,[r1;r2],r));
    min0 = min(min0,min(eig(PTr)));
    for(sg = [-1 1])
        mu = sg*nu*[-r(2); r(1)];
        dPT = double(subs(dP1,[tau;r1;r2],[T;r]))*mu(1)+double(subs(dP2,[tau;r1;r2],[T;r]))*mu(2);
        max2 = max(max2,max(eig(dPT+Ar'*PTr+PTr*Ar)));
        for(s = tg)
            Ps = double(subs(P,[tau;r1;r2],[s;r]));
            dPs = double(subs(dP1,[tau;r1;r2],[s;r]))*mu(1)+double(subs(dP2,[tau;r1;r2],[s;r]))*mu(2);
            L = double(subs(dPtau,[tau;r1;r2],[s;r]))+dPs+Ar'*Ps+Ps*Ar;
            max1 = max(max1,max(eig(L)));
        end
    end
    for(bp = bg)
        P0p = double(subs(P,[tau;r1;r2],[0;cos(bp);sin(bp)]));
        max3 = max(max3,max(eig(P0p-PTr)));
    end
end
disp('***************************************************')
disp('The minimum eigenvalue (must be positive) of P(T,rho) is')
disp(min0)
disp('The maximum eigenvalue (must be negative) of the flow condition for tau in [0,T] is')
disp(max1)
disp('The maximum eigenvalue (must be negative) of the flow condition for tau >= T is')
disp(max2)
disp('The maximum eigenvalue (must be negative) of the jump condition P(0,rho+)-P(T,rho) is')
disp(max3)
disp('***************************************************')

disp('Press any key to simulate the system');
pause

% Angle trajectory: |d beta/dt| <= nu between jumps, new random angle at each jump
N = 10;
seqT = T+rand(1,N);
phi = 2*pi*rand(1,N);
betaf = @(t,k) phi(k)+sin(nu*t);
rhof = @(t,k) [cos(betaf(t,k)); sin(betaf(t,k))];
Af = @(s,r) [Au [r(1) r(2); -r(2) r(1)];
             v*[r(1) -r(2); r(2) r(1)]*(-eye(2)/2-Au) -v*eye(2)];
Jf = @(r) J;
x0 = [-1 1 -1 1];
[t,x,rhot] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT);

clear all
close all
clc
echo on;

% Example of Section 4.3 of the Nonlinear Analysis: Hybrid Systems paper, with the
% timer-independent gain-scheduled controller uc(t) = Kc(rho(t))*x(t) of Theorem 18.
% The relaxed conditions are more conservative, so the parameter range is reduced to
% [0,0.6], as in the paper.

pvar rho         % parameter

%% Matrices of the LPV system
A = [3-rho 1;
     1-rho 2+rho];
Bc = [1;
      1+rho];
J = eye(2);      % the state does not jump, only the parameter does
Bd = [];         % no control input at the jumps

%% Parameters
rhomax = 0.6;
nu = 5/3;
param.vars = rho;
param.box = [0 rhomax];   % rho(t) in [0,0.6]
param.rate = nu*[-1 1];   % |d rho/dt| <= 5/3 between the jumps

% Degree of the polynomial variables in the SOS program
d = 2;

% Minimum dwell-time
T = 0.05;

opt.eps = 1e-2;
echo off

disp('Press any key to solve for the SOS conditions.')
pause
% We solve the conditions
[Kc,Kd,Q,Y,Uc,Ud,info] = MinDT_LPV_Stabilization_TimerIndependent(A,Bc,J,Bd,param,T,d,opt);

disp('The problem has been solved sucessfully if info.pinf==0, info.dinf==0 and info.numerr==0.');
if(info.problem~=0)
   error('The problem has not been properly solved.');
end
disp('The controller gain Kc(rho) for rho = 0, 0.3 and 0.6 is')
disp([Kc(0); Kc(0.3); Kc(0.6)])
disp('Press any key to simulate the closed-loop system');
pause

% Parameter trajectory: smooth with |d rho/dt| <= nu between jumps, with a new random
% phase at each jump time (equation (61) of the paper)
N = 40;
seqT = T+0.2*rand(1,N);
phi = 2*pi*rand(1,N);
rhof = @(t,k) rhomax/2*(1+sin(2*nu*t/rhomax+phi(k)));
Af = @(s,r) [3-r 1; 1-r 2+r]+[1; 1+r]*Kc(r);
Jf = @(r) J;
x0 = [-1 1];
[t,x,rhot] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT);

disp('***************************************************')
disp('The norm of the state at the initial and final times is')
disp([norm(x(1,:)) norm(x(end,:))])
disp('***************************************************')

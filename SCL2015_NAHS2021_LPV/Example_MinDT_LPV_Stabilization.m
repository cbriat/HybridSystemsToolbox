clear all
close all
clc
echo on;

% Example of Section 4.3 of the Nonlinear Analysis: Hybrid Systems paper (Section 3.3
% of the Systems & Control Letters paper). This system is not quadratically
% stabilizable, and the parameter is not differentiable, so neither quadratic nor
% robust stabilization applies. We design a timer-dependent gain-scheduled controller
%      uc(t_k+tau) = Kc(min(tau,T),rho(t_k+tau))*x(t_k+tau)

pvar rho         % parameter

%% Matrices of the LPV system
A = [3-rho 1;
     1-rho 2+rho];
Bc = [1;
      1+rho];
J = eye(2);      % the state does not jump, only the parameter does
Bd = [];         % no control input at the jumps

%% Parameters
param.vars = rho;
param.box = [0 1];      % rho(t) in [0,1]
param.rate = [-1 1];    % |d rho/dt| <= 1 between the jumps

% Degree of the polynomial variables in the SOS program
d = 3;

% Minimum dwell-time
T = 0.05;

opt.eps = 1e-2;
echo off

disp('Press any key to solve for the SOS conditions.')
pause
% We solve the conditions
[Kc,Kd,X,Uc,Ud,info] = MinDT_LPV_Stabilization(A,Bc,J,Bd,param,T,d,opt);

disp('The problem has been solved sucessfully if info.pinf==0, info.dinf==0 and info.numerr==0.');
if(info.problem~=0)
   error('The problem has not been properly solved.');
end
disp('The controller gain Kc(tau,rho) for (tau,rho) = (0,0), (T,0), (0,1) and (T,1) is')
disp([Kc(0,0); Kc(T,0); Kc(0,1); Kc(T,1)])
disp('Press any key to simulate the closed-loop system');
pause

% Parameter trajectory: smooth with |d rho/dt| <= 1 between jumps, with a new random
% phase at each jump time (equation (61) of the paper)
nu = param.rate(2);
rhomax = param.box(2);
N = 40;
seqT = T+0.2*rand(1,N);
phi = 2*pi*rand(1,N);
rhof = @(t,k) rhomax/2*(1+sin(2*nu*t/rhomax+phi(k)));
Af = @(s,r) [3-r 1; 1-r 2+r]+[1; 1+r]*Kc(s,r);
Jf = @(r) J;
x0 = [-1 1];
[t,x,rhot] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT);

disp('***************************************************')
disp('The norm of the state at the initial and final times is')
disp([norm(x(1,:)) norm(x(end,:))])
disp('***************************************************')

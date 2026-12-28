clear all
close all
clc
echo on;

% The system of Section 3.3 of the Systems & Control Letters paper, with a piecewise
% constant parameter that changes value every T units of time. We design a
% timer-dependent gain-scheduled controller
%      uc(t_k+tau) = Kc(tau,rho(t_k))*x(t_k+tau)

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
param.box = [0 1];      % rho(t) in [0,1], piecewise constant (no rate given)

% Degree of the polynomial variables in the SOS program
d = 2;

% Constant dwell-time
T = 0.05;

opt.eps = 1e-2;
echo off

disp('Press any key to solve for the SOS conditions.')
pause
% We solve the conditions
[Kc,Kd,X,Uc,Ud,info] = ConstantDT_LPV_Stabilization(A,Bc,J,Bd,param,T,d,opt);

disp('The problem has been solved sucessfully if info.pinf==0, info.dinf==0 and info.numerr==0.');
if(info.problem~=0)
   error('The problem has not been properly solved.');
end
disp('Press any key to simulate the closed-loop system');
pause

% Piecewise constant parameter, new random value every T units of time
N = 100;
seqT = T*ones(1,N);
rhov = param.box(2)*rand(1,N);
rhof = @(t,k) rhov(k);
Af = @(s,r) [3-r 1; 1-r 2+r]+[1; 1+r]*Kc(s,r);
Jf = @(r) J;
x0 = [-1 1];
[t,x,rhot] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT);

disp('***************************************************')
disp('The norm of the state at the initial and final times is')
disp([norm(x(1,:)) norm(x(end,:))])
disp('***************************************************')

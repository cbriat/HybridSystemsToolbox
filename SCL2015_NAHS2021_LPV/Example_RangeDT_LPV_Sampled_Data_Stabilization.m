clear all
close all
clc
echo on;

% Example 23 of the Nonlinear Analysis: Hybrid Systems paper: design of a
% gain-scheduled sampled-data controller
%      u(t_k+tau) = K1(rho(t_k))*x(t_k) + K2(rho(t_k))*u(t_k)
% for aperiodic sampling periods T_k in [Tmin,Tmax].

pvar rho         % parameter

%% Matrices of the LPV system
A = [0 1;
     0.1 0.4+0.6*rho];
B = [0;
     1];

%% Parameters: rho(t) = sin(nu*t)
nu = 1;
param.vars = rho;
param.box = [-1 1];       % rho(t) in [-1,1]
param.rate = nu*[-1 1];   % |d rho/dt| <= nu

% Degree of the polynomial variables in the SOS program
d = 2;

% Range of sampling periods
Tmin = 0.001;
Tmax = 0.4;

opt.eps = 1e-2;
echo off

disp('Press any key to solve for the SOS conditions.')
pause
% We solve the conditions
[K,X,U,info] = RangeDT_LPV_Sampled_Data_Stabilization(A,B,param,Tmin,Tmax,d,opt);

disp('The problem has been solved sucessfully if info.pinf==0, info.dinf==0 and info.numerr==0.');
if(info.problem~=0)
   error('The problem has not been properly solved.');
end
disp('The controller gain [K1(rho) K2(rho)] for rho = -1, 0 and 1 is')
disp([K(-1); K(0); K(1)])
disp('Press any key to check the closed-loop system for frozen parameter values');
pause

% For frozen parameter values and periodic sampling, the transition matrix of the
% augmented state (x,u) over one sampling period must be Schur stable
n = size(A,1);
m = size(B,2);
maxrho = 0;
for(r = linspace(param.box(1),param.box(2),21))
    Aa = [double(subs(A,rho,r)) B; zeros(m,n+m)];
    Ja = [eye(n) zeros(n,m); K(r)];
    for(T = linspace(Tmin,Tmax,21))
        maxrho = max(maxrho,max(abs(eig(Ja*expm(Aa*T)))));
    end
end
disp('***************************************************')
disp('The maximum spectral radius (must be less than 1) of the transition matrices is')
disp(maxrho)
disp('***************************************************')

disp('Press any key to simulate the closed-loop system');
pause

% Aperiodic sampling periods in [Tmin,Tmax] and rho(t) = sin(nu*t)
N = 40;
seqT = Tmin+(Tmax-Tmin)*rand(1,N);
rhof = @(t,k) sin(nu*t);
Af = @(s,r) [0 1 0; 0.1 0.4+0.6*r 1; 0 0 0];
Jf = @(r) [eye(n) zeros(n,m); K(r)];
x0 = [-1 1];
z0 = [x0 K(rhof(0,1))*[x0 0]'];   % first control update at t = 0, with u(0) = 0
[t,z,rhot] = SimLPVImpSyst(Af,Jf,rhof,z0,seqT);

disp('***************************************************')
disp('The norm of the state at the initial and final times is')
disp([norm(z(1,1:n)) norm(z(end,1:n))])
disp('***************************************************')

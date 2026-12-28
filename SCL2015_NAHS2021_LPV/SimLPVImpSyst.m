function [t,x,rho,hf] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT,options)
% Copyright (C)2026 Corentin Briat
% Simulates the LPV system with jumps
%              dx/dt = A(tau,rho(t))*x,    t in (t_k, t_k+1]
%              x(t_k^+) = J(rho(t_k))*x(t_k)
% where tau = t - t_k is the time elapsed since the last jump, and plots the state and
% the parameter trajectories.
%
% [t,x,rho,hf] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT)
% [t,x,rho,hf] = SimLPVImpSyst(Af,Jf,rhof,x0,seqT,options)
%
%  - Af is a function handle: Af(tau,rho) is the state matrix (for a closed-loop
%    system, A(tau,rho)+Bc(tau,rho)*Kc(tau,rho))
%  - Jf is a function handle: Jf(rho) is the jump matrix (for a closed-loop system,
%    J(rho)+Bd(rho)*Kd(rho)). Use Jf = @(rho) eye(n) for a system without state jumps.
%  - rhof is a function handle: rhof(t,k) is the parameter vector at time t in the k-th
%    interval (t_k-1, t_k], k = 1, 2, ... It may differ from one interval to the next,
%    which models parameter discontinuities at the jump times.
%  - x0 is the initial condition
%  - seqT is the vector of dwell-times T_k = t_k+1 - t_k
%  - options (optional) is a structure with the fields
%       plot   true (default) to plot the trajectories
%       ode    options passed to ode45 (default: odeset('RelTol',1e-8,'AbsTol',1e-10))
%  - t, x and rho are the time vector, the state trajectory (one row per time) and the
%    parameter trajectory (one row per time). A jump appears as two consecutive
%    samples at the same time.
%  - hf is the figure handle (empty when options.plot is false)

if(nargin<5)
    error('Argument missing');
end
if(nargin<6), options = struct(); end
if(~isfield(options,'plot')), options.plot = true; end
if(~isfield(options,'ode')), options.ode = odeset('RelTol',1e-8,'AbsTol',1e-10); end

x0 = x0(:);
n = length(x0);
t = []; x = []; rho = [];
tk = 0;
xk = x0;
for(k=1:length(seqT))
    f = @(s,z) Af(s-tk,rhof(s,k))*z;
    [ts,xs] = ode45(f,[tk tk+seqT(k)],xk,options.ode);
    rs = cell2mat(arrayfun(@(s) reshape(rhof(s,k),1,[]),ts,'UniformOutput',false));
    t = [t; ts]; x = [x; xs]; rho = [rho; rs]; %#ok<AGROW>
    tk = tk+seqT(k);
    % jump with the parameter value before the jump
    xk = Jf(rhof(tk,k))*xs(end,:).';
    if(k<length(seqT))
        t = [t; tk]; x = [x; xk.']; rho = [rho; reshape(rhof(tk,k+1),1,[])]; %#ok<AGROW>
    end
end

hf = [];
if(options.plot)
    hf = figure;
    subplot(2,1,1)
    plot(t,x,'LineWidth',2)
    xlabel('Time')
    ylabel('States')
    lab = arrayfun(@(i) sprintf('x_%d',i),1:n,'UniformOutput',false);
    legend(lab,'Location','best')
    grid on
    subplot(2,1,2)
    plot(t,rho,'LineWidth',2)
    xlabel('Time')
    ylabel('Parameters')
    grid on
end
end

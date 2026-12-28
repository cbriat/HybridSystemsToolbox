function [t,x,hf,hl] = SimImpSyst(A,J,x0,seqT,options)
% Copyright (C)2017 Corentin Briat
% Simulate the linear impulsive system
%              dx/dt = A*x
%                x^+ = J*x
%               x(0) = x0
% with dwell-times contained in the vector seqT using the parameters in the
% option field.
%
% [t,x,hf,hl] = SimImpSyst(A,J,x0,seqT,options)
%
%   - t is the simulation time vector
%   - x is the simulated state trajectory
%   - hf is handle to the plotted figure
%   - hl is the handle to the lines in the figure
%
%  The option parameter contains the following fields
%   - domain: when the matrix A depends on the timer, domain is equal to
%   the maximal value this timer can take (only useful in the case of minimum
%   dwell-time but must always be specified at the moment).

As = sym(A);
Loptions = options;
Loptions.Af = inline(As,'tau');

if((size(A,1)~=size(A,2))||(size(J,1)~=size(J,2))||(size(A,1)~=size(J,1))||(isreal(A)==0)||(isreal(J)==0))
  error('The matrices A and J must be real square matrices with identical dimensions')  
end

if(sum(seqT<=0)>0)
  error('The vector seqT must contain positive entries')  
end
% We set the field to 0 if it has not been specified
if(isfield(options,'minDT')==0)
   Loptions.minDT = 0;
end

% Initial condition
x0loc = x0;

% We simulate the system
t = [];
x = [];
idx = [1];
for(i=1:length(seqT))
    % We simulate the flow over the i-th flow period
    [tempt,tempx] = ode45(@(t,x) flow(t,x,Loptions),[0 seqT(i)],x0loc);    
    % We stack the newly generated time vector and shift it to make it
    % consistent with the previous flow period
    if(i==1)
        t = [t;tempt];
    else
        t = [t;t(end)+tempt];
    end
    
    % We update the state vector
    x = [x;tempx];
    % We store the time index where the coming jump occurs
    idx = [idx;length(t)];
    % The state jumps and we use this value as the initial condition for
    % the next flow period
    x0loc = x(end,:)*J';
end

% We plot the time evolution of the state of the system
hf = figure;
for(i=1:length(idx)-1)    
    if(i==1)
        hl = plot(t(idx(i):idx(i+1)),x(idx(i):idx(i+1),:));
        ax = gca;
        ax.ColorOrderIndex = 1;        
    else
        plot(t(idx(i):idx(i)+1),x(idx(i):idx(i)+1,:),'--');
        ax = gca;
        ax.ColorOrderIndex = 1;
        
        plot(t(idx(i)+1:idx(i+1)),x(idx(i)+1:idx(i+1),:))
        ax = gca;
        ax.ColorOrderIndex = 1;        
    end
    hold on
end
ax = axis;
axis([0 t(end) min(min(x)) max(max(x))]);
xlabel('Time','Interpreter','Latex')
ylabel('States','Interpreter','Latex')

return
end

function out = flow(t,x,opt)

Af = opt.Af;
T = opt.minDT;

% The clock saturates when a minimum dwell-time condition is considered
if(T>0)
    tl = min([t T]);
else
    tl = t;
end

% The derivative of the state of the system
out = Af(tl)*x;
end
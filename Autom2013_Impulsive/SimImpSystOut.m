function [t,td,x,yc,yd,hf,hl] = SimImpSystOut(A,J,Cc,Cd,x0,seqT,options)
% Copyright (C)2017 Corentin Briat
% Simulate the linear impulsive system
%              dx/dt = A*x
%                x^+ = J*x
%               x(0) = x0
%                 yc = Cc*x
%                 yd = Cd*x
% with dwell-times contained in the vector seqT using the parameters in the
% option argument.
%
% [t,td,x,yc,yd,hf,hl] = SimImpSyst(A,J,Cc,Cd,x0,seqT,options)
%
%   - t is the continuous-time simulation time vector
%   - td is the discrete-time simulation time vector
%   - x is the simulated state trajectory
%   - yc is the continuous-time output
%   - yd is the discrete-time output
%   - hf is handle to the plotted figures
%   - hl is the handle to the lines in the figures
%
%  The option parameter contains the following fields
%   - minDT: must be set to the value of the minimum dwell-time when this
%   dwell-time is considered.

As = sym(A);

Loptions = options;
Loptions.Af = inline(As,'tau');
Loptions.n = size(A,1);
Loptions.nd = size(Cd,1);

% if((isfield(options,'domain')==0)&&norm(double(subs(diff(As,'tau'),'tau')))==0)
%    error('Field domain in options must be provided when the matrix A is not constant');
% end
if((size(A,1)~=size(A,2))||(size(J,1)~=size(J,2))||(size(A,1)~=size(J,1))||(isreal(A)==0)||(isreal(J)==0))
  error('The matrices A and J must be real square matrices with identical dimensions')  
end

if(isempty(Cc))    
    Loptions.maxCc = 0;
    Loptions.nc = 0;
    Loptions.Ccf = [];
    Loptions.dCcf = [];
else
    if(size(Cc,2)~=size(A,2))
        error('The matrices Cc must have a number of columns equal to that of the matrix A')
    end
    Loptions.nc = size(Cc,1);
    Ccs = sym(Cc);
    dCcs = diff(Ccs,'tau');
    Loptions.Ccf = inline(Ccs,'tau');
    Loptions.dCcf = inline(dCcs,'tau');
    Loptions.maxCc = norm(Loptions.Ccf(0));
    for(i=1:length(seqT))
        Loptions.maxCc = max([Loptions.maxCc norm(Loptions.Ccf(seqT(i)))]);
    end
end

if((isempty(Cd)~=1)&&(size(Cd,2)~=size(A,2)))
  error('The matrices Cd must have a number of columns equal to that of the matrix A')  
end

if((Loptions.maxCc+norm(Cd)==0)||(isempty(Cc)&&isempty(Cd)))
   warning on;
   warning('Both output matrices are zero. Running the function SimImpSyst instead.')
   warning off;
   [t,x,hf,hl] = SimImpSyst(A,J,x0,seqT,options);
   td = [];
   yc = [];
   yd = [];
   return   
end
if(sum(seqT<=0)>0)
  error('The vector seqT must contain positive entries')  
end
% We set the field to 0 if it has not been specified
if(isfield(options,'minDT')==0)
   Loptions.minDT = 0;
end


% Initial condition
if(Loptions.maxCc~=0)
    x0loc = [x0 (Loptions.Ccf(0)*x0')' 0];
else
    x0loc = [x0 0];
end


% We simulate the system
t = [];
xa = [];
yd = [];
td = [];
idx = [1];
for(i=1:length(seqT))
    % We simulate the flow over the i-th flow period
    [tempt,tempx] = ode45(@(t,xa) flow(t,xa,Loptions),[0 seqT(i)],x0loc);    
    % We stack the newly generated time vector and shift it to make it
    % consistent with the previous flow period
    if(i==1)
        t = [t;tempt];
    else
        t = [t;t(end)+tempt];
    end    
    
    % We update the augmented state vector
    xa = [xa;tempx];
    % We store the time index where the coming jump occurs
    idx = [idx;length(t)];
    
    % Depending on the type of dwell-time we use different clock values.
    % More specifically, the clock variable saturates to the dwell-time
    % value in the minimum dwell-time case
    if(Loptions.minDT>0)
        tl = min([xa(end,end) options.minDT]);
    else
        tl = xa(end,end);
    end
    % We build the extended jump matrix
    if(Loptions.maxCc~=0)
        Ja = [J zeros(Loptions.n,Loptions.nc);
            Loptions.Ccf(tl)*J zeros(Loptions.nc,Loptions.nc)];
    else
        Ja = J;
    end
    
    % The initial condition for the next flow period is given by the value
    % after jump of the state
    x0loc = [xa(end,1:end-1)*Ja' 0];
    
    % We update the value of the discrete-time output and the corresponding
    % vector of discrete time
    if(norm(Cd)~=0)
        yd = [yd;xa(end,1:Loptions.n)*Cd'];
    else
        yd = [];
    end
    td = [td; t(end)];
end

% We split the augmented state vector to get the state of the system and
% the continuous-time output
x = xa(:,1:size(A,1));
yc = xa(:,size(A,1)+1:end-1);

% We plot the time evolution of the state of the system
hf(1) = figure;
for(i=1:length(idx)-1)    
    if(i==1)
        hl1 = plot(t(idx(i):idx(i+1)),x(idx(i):idx(i+1),:));
        ax = gca;
        ax.ColorOrderIndex = 1;% We reset the color     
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

% We plot the time evolution of the contiuous- and discrete-time outputs
if((norm(Cd)==0)||(isempty(Cd)))
    hf(2) = figure;
    for(i=1:length(idx)-1)
            if(i==1)
                hl = plot(t(idx(i):idx(i+1)),yc(idx(i):idx(i+1),:));
                ax = gca;
                ax.ColorOrderIndex = 1;
            else
                plot(t(idx(i):idx(i)+1),yc(idx(i):idx(i)+1,:),'--');
                ax = gca;
                ax.ColorOrderIndex = 1;
                
                plot(t(idx(i)+1:idx(i+1)),yc(idx(i)+1:idx(i+1),:))
                ax = gca;
                ax.ColorOrderIndex = 1;
            end
            hold on
        end
        ax = axis;
        if(min(min(yc))~=max(max(yc)))
            axis([0 t(end) min(min(yc)) max(max(yc))]);
        else
            axis([0 t(end) ax(3) ax(4)]);
        end
        xlabel('Time','Interpreter','Latex')
        ylabel('Continuous output','Interpreter','Latex')
    
else if(Loptions.maxCc==0)
       hf(2) = figure; 
       ax = gca;
        for(i=1:length(td))
            plot([td(i) td(i)],[0 yd(i)]);
            hold on
            ax.ColorOrderIndex = 1;
            plot(td(i),yd(i),'o');
            ax.ColorOrderIndex = 1;
        end
        xlabel('Time','Interpreter','Latex')
        ylabel('Discrete output','Interpreter','Latex')
        ax = axis;
        if(min(min(yd))~=max(max(yd)))
            axis([0 t(end) min(min(yd)) max(max(yd))]);
        else
            axis([0 t(end) ax(3) ax(4)]);
        end
        
        hl = [hl1];
        
    else
        hf(2) = figure;
        subplot(2,1,1)
        for(i=1:length(idx)-1)
            if(i==1)
                hl2 = plot(t(idx(i):idx(i+1)),yc(idx(i):idx(i+1),:));
                ax = gca;
                ax.ColorOrderIndex = 1;
            else
                plot(t(idx(i):idx(i)+1),yc(idx(i):idx(i)+1,:),'--');
                ax = gca;
                ax.ColorOrderIndex = 1;
                
                plot(t(idx(i)+1:idx(i+1)),yc(idx(i)+1:idx(i+1),:))
                ax = gca;
                ax.ColorOrderIndex = 1;
            end
            hold on
        end
        ax = axis;
        if(min(min(yc))~=max(max(yc)))
            axis([0 t(end) min(min(yc)) max(max(yc))]);
        else
            axis([0 t(end) ax(3) ax(4)]);
        end
        xlabel('Time','Interpreter','Latex')
        ylabel('Continuous output','Interpreter','Latex')
        subplot(2,1,2)
        ax = gca;
        for(i=1:length(td))
            plot([td(i) td(i)],[0 yd(i)]);
            hold on
            ax.ColorOrderIndex = 1;
            plot(td(i),yd(i),'o');
            ax.ColorOrderIndex = 1;
        end
        xlabel('Time','Interpreter','Latex')
        ylabel('Discrete output','Interpreter','Latex')
        ax = axis;
        if(min(min(yd))~=max(max(yd)))
            axis([0 t(end) min(min(yd)) max(max(yd))]);
        else
            axis([0 t(end) ax(3) ax(4)]);
        end
        
        hl = [hl1; hl2];
    end
end


return
end

function out = flow(t,x,opt)

Af = opt.Af;
Ccf = opt.Ccf;
dCcf = opt.dCcf;
maxCc = opt.maxCc;

% The clock saturates when a minimum dwell-time condition is considered
T = opt.minDT;
if(T>0)
    tl = min([t T]);
else
    tl = t;
end

% The derivative of the state of the system
% The first row is the derivative of the state, the second one in the
% derivative of the continuous-time output and the last one is the clock
if(maxCc~=0)
    out = [[Af(tl) zeros(opt.n,opt.nc+1);
        dCcf(tl)+Ccf(tl)*Af(tl) zeros(opt.nc,opt.nc+1)]*x;
        1];
else
    out = [[Af(tl) zeros(opt.n,1)]*x;
        1];
end
end
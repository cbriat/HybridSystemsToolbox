function [t,x,h,uc,td,ud] = SimStochImpSystPaths(A,Ec,J,Ed,x0,dt,seqT,options)

seqT = round(seqT/dt)*dt;
tt = [0:dt:sum(seqT)];
taut = [0:dt:max(seqT)];
seqTcs = cumsum(seqT);

issymA = length(symvar(sym(A)));
issymEc = length(symvar(sym(Ec)));

n = size(A,1);

% Aa = blkdiag(A,kron(eye(n),A)+kroni,:)(A,eye(n))+kron(Ec,Ec));
domain = Inf;
if(issymA>0)   
   Af = inline(A,'tau');
   domain = options.domain;
end
if(issymEc>0)   
   Ecf = inline(Ec,'tau');   
end

if(isfield(options,'Kc'))
    Kcf = inline(options.Kc);
    nouc = 0;
else
    Kcf = inline(sym(zeros(1,size(A,1))));
    nouc = 1;
end
if(isfield(options,'Kd'))
    Kd = options.Kd;
    noud = 0;
else
    Kd = zeros(1,n);
    noud = 1;
end

if(size(x0,1)==1)
    x0loc = x0;    
else    
    x0loc = x0';
end
uc0loc = x0loc*Kcf(0)';


t = [];
td = [];
x = [];
uc = [];
ud = [];
idx = [1];
for(i=1:length(seqT))   
    if(issymA+issymEc==0)         
        cpt = 1;
        tempx = x0loc;
        tempu = uc0loc;
        tempt = 0;
        while(taut(cpt)<seqT(i))
            tempx(cpt+1,1:n) = tempx(cpt,:)+dt*(A*tempx(cpt,:)')'+sqrt(dt)*randn*(Ec*tempx(cpt,:)')';
            tempu(cpt+1,:) = tempx(cpt+1,:)*Kcf(min([domain taut(cpt+1)]))';            
            
            tempt = [tempt;taut(cpt)];
            cpt = cpt+1;           
        end
    else        
        cpt = 1;
        tempx = x0loc;
        tempu = uc0loc;
        tempt = 0;
        while(taut(cpt)<seqT(i))
            if(issymA>0)
               Aloc =  Af(min([domain taut(cpt)]));
            end
            if(issymEc>0)
               Ecloc =  Ecf(min([domain taut(cpt)]));
            end            
            tempx(cpt+1,1:n) = tempx(cpt,:)+dt*(Aloc*tempx(cpt,:)')'+sqrt(dt)*randn*(Ec*tempx(cpt,:)')';
            tempu(cpt+1,:) = tempx(cpt+1,:)*Kcf(min([domain taut(cpt+1)]))';
            
            tempt = [tempt;taut(cpt)];
            cpt = cpt+1;           
        end
    end
    
    if(i==1)
        t = [t;tempt];
    else
        t = [t;t(end)+tempt];
    end
        
    x = [x;tempx];
    uc = [uc;tempu];
    ud = [ud;x(end,:)*Kd'];
    td = [td;t(end)];
    idx = [idx;length(t)];
    x0loc = ((J+Ed*rand)*x(end,:)')';
    uc0loc = x0loc*Kcf(min([domain tempt(end)]))';           
    
end

h(1) = figure;
for(i=1:length(idx)-1)    
    if(i==1)
        plot(t(idx(i):idx(i+1)),x(idx(i):idx(i+1),:));
        ax = gca;
        ax.ColorOrderIndex = 1;        
    else
        plot(t(idx(i):idx(i)+1),x(idx(i):idx(i)+1,:),'--');
        ax = gca;
        ax.ColorOrderIndex = 1;
        
        plot(t(idx(i)+1:idx(i+1)),x(idx(i)+1:idx(i+1),:));
        ax = gca;
        ax.ColorOrderIndex = 1;        
    end
    hold on
end
ax = axis;
axis([0 t(end) min(min(x)) max(max(x))]);
ttl = title('State $x(t)$ vs. Time');
ttl.FontSize = 15;
ttl.Interpreter = 'Latex';
% xl = xlabel('Time','Interpreter','Latex');
% yl = ylabel('Sample paths','Interpreter','Latex');
% 
% xl = xlabel('Time','Interpreter','Latex');
% xl.FontSize = 25;
% 
% yl = ylabel('$State x(t)$','Interpreter','Latex');
% yl.FontSize = 25;



if((nouc==0)&&(noud==0))
    h(2) = figure;
    
    subplot(2,1,1);
    plot(t,uc)
    ax = axis;
    axis([0 t(end) min(min(uc)) max(max(uc))]);
    xlabel('Time','Interpreter','Latex')
    ylabel('CT control inputs','Interpreter','Latex');
    
    subplot(2,1,2);
    for(zz=1:length(td))
        plot([td(zz)  td(zz)], [0 ud(zz)]);
        hold on
        plot(td(zz),ud(zz),'o');
    end
    ax = axis;
    axis([0 t(end) min(min(ud)) max(max(ud))]);
    xlabel('Time','Interpreter','Latex')
    ylabel('DT control inputs','Interpreter','Latex');
else if(nouc==0)
        h(2) = figure;
        plot(t,uc)
        ax = axis;
        axis([0 t(end) min(min(uc)) max(max(uc))]);
        xlabel('Time','Interpreter','Latex')
        ylabel('CT control inputs','Interpreter','Latex');
    else if (noud==0)
            h(2) = figure;
            for(zz=1:length(td))
                plot([td(zz)  td(zz)], [0 ud(zz)]);
                hold on
                plot(td(zz),ud(zz),'o');
            end
            ax = axis;
            axis([0 t(end) min(min(ud)) max(max(ud))]);
            xlabel('Time','Interpreter','Latex')
            ylabel('DT control inputs','Interpreter','Latex');
        end
    end
end




return
end
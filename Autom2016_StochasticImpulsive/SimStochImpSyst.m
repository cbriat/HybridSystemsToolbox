function [t,E,V,h,uc,td, ud] = SimStochImpSyst(A,Ec,J,Ed,E0,V0,seqT,options)
global simstruct

issym = length(symvar(sym(A)));
n = size(A,1);

Aa = blkdiag(A,kron(eye(n),A)+kron(A,eye(n))+kron(Ec,Ec));

if(issym==0)   
   sys = ss(Aa,[],eye(size(Aa,1)),[]);
   simstruct.domain = Inf;
else
   simstruct.Af = inline(Aa,'tau');
   simstruct.domain = options.domain;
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
x0loc = [E0;vec(V0)];

td = [];
ud = [];
uc = [];
t = [];
x = [];
idx = [1];
for(i=1:length(seqT))   
    T = seqT(i,1);
    gu = [];
    
        
    if(issym==0)
        [tempx,tempt,~] = initial(sys,x0loc,T);
%         tempx
        gu = [gu;tempx(:,1:n)*Kcf(0)'];
    else
        [tempt,tempx] = ode45(@(t,x) flowTV(t,x),[0 T],x0loc);
        %         if(i==1)
        for(ii=1:length(tempt))
            gu = [gu; tempx(ii,1:n)*Kcf(min([tempt(ii) simstruct.domain]))'];            
        end
%         else
%             for(ii=1:length(tempt))                
%                 gu = [gu; (tempx(ii,1:n)*Kcf(tempt(ii)-t(end))')];
%             end
%         end
        
    end    
    
    if(i==1)
        t = [t;tempt];
    else
        t = [t;t(end)+tempt];
    end
    
    
    uc = [uc; gu];
    x = [x;tempx];
    idx = [idx;length(t)];
    x0loc = zeros(n+n^2,1);
    x0loc(1:n,1) = J*x(end,1:n)';
    td = [td;t(end)];
    ud = [ud;x(end,1:n)*Kd'];
    x0loc(n+1:end,1) = (kron(J,J)+kron(Ed,Ed))*x(end,n+1:end)';
end

E = x(:,1:n);
V = x(:,n+1:end);
Vr = V(:,[0:n-1]*n+[1:n]);

h(1) = figure;
for(i=1:length(idx)-1)    
    if(i==1)
        plot(t(idx(i):idx(i+1)),E(idx(i):idx(i+1),:));
        ax = gca;
        ax.ColorOrderIndex = 1;        
    else
        plot(t(idx(i):idx(i)+1),E(idx(i):idx(i)+1,:),'--');
        ax = gca;
        ax.ColorOrderIndex = 1;
        
        plot(t(idx(i)+1:idx(i+1)),E(idx(i)+1:idx(i+1),:))
        ax = gca;
        ax.ColorOrderIndex = 1;        
    end
    hold on
end
ax = axis;
axis([0 t(end) min(min(x)) max(max(x))]);

ttl = title('Mean $\textnormal{E}[x(t)]$ vs. Time');
ttl.Interpreter = 'Latex';
ttl.FontSize = 15;
% 
% xl = xlabel('Time','Interpreter','Latex');
% xl.FontSize = 25;
% 
% yl = ylabel('Mean $\textnormal{E}[x(t)]$','Interpreter','Latex');
% yl.FontSize = 25;


% h(2) = figure;
% for(i=1:length(idx)-1)    
%     if(i==1)
%         plot(t(idx(i):idx(i+1)),V(idx(i):idx(i+1),:));
%         ax = gca;
%         ax.ColorOrderIndex = 1;        
%     else
%         plot(t(idx(i):idx(i)+1),V(idx(i):idx(i)+1,:),'--');
%         ax = gca;
%         ax.ColorOrderIndex = 1;
%         
%         plot(t(idx(i)+1:idx(i+1)),V(idx(i)+1:idx(i+1),:))
%         ax = gca;
%         ax.ColorOrderIndex = 1;        
%     end
%     hold on
% end
% ax = axis;
% axis([0 t(end) min(min(x)) max(max(x))]);
% xlabel('Time','Interpreter','Latex')
% ylabel('Covariances','Interpreter','Latex')

% h = figure;
% for(i=1:length(idx)-1)    
%     if(i==1)
%         plot(t(idx(i):idx(i+1)),V(idx(i):idx(i+1),:));
%         ax = gca;
%         ax.ColorOrderIndex = 1;        
%     else
%         plot(t(idx(i):idx(i)+1),V(idx(i):idx(i)+1,:),'--');
%         ax = gca;
%         ax.ColorOrderIndex = 1;
%         
%         plot(t(idx(i)+1:idx(i+1)),V(idx(i)+1:idx(i+1),:))
%         ax = gca;
%         ax.ColorOrderIndex = 1;        
%     end
%     hold on
% end
% ax = axis;
% axis([0 t(end) min(min(x)) max(max(x))]);
% xlabel('Time','Interpreter','Latex')
% ylabel('Covariances','Interpreter','Latex')

h(2) = figure;
for(k1=1:n)
   for(k2=1:n)       
       subplot(n,n,(k2-1)*n+k1)
       for(i=1:length(idx)-1)
           if(i==1)
               plot(t(idx(i):idx(i+1)),V(idx(i):idx(i+1),(k2-1)*n+k1));
               ax = gca;
               ax.ColorOrderIndex = 1;
           else
               plot(t(idx(i):idx(i)+1),V(idx(i):idx(i)+1,(k2-1)*n+k1),'--');
               ax = gca;
               ax.ColorOrderIndex = 1;
               
               plot(t(idx(i)+1:idx(i+1)),V(idx(i)+1:idx(i+1),(k2-1)*n+k1));
               ax = gca;
               ax.ColorOrderIndex = 1;
           end
           hold on
end

ax = axis;
axis([0 t(end) min(min(V(:,(k2-1)*n+k1))) max(max(V(:,(k2-1)*n+k1)))]);
   end
end
ha = axes('Position',[0 0 1 1],'Xlim',[0 1],'Ylim',[0 1],'Box','off','Visible','off','Units','normalized', 'clipping' , 'off');

ttl = text(0.5, 1,'Covariance matrix $\textnormal{E}[x(t)x(t)^T]$ vs. Time','HorizontalAlignment','center','VerticalAlignment', 'top');
ttl.Interpreter = 'Latex';
ttl.FontSize = 15;

% xl = text(0.5, 0,'Time','HorizontalAlignment','center','VerticalAlignment','bottom');
% xl.Interpreter = 'Latex';
% xl.FontSize = 15;


if((nouc==0)&&(noud==0))
    h(3) = figure;
    
    subplot(2,1,1);
    plot(t,uc)
    ax = axis;
    axis([0 t(end) min(min(uc)) max(max(uc))]);
    xlabel('Time','Interpreter','Latex')
    ylabel('Mean CT control inputs','Interpreter','Latex');
    
    subplot(2,1,2);
    for(zz=1:length(td))
        plot([td(zz)  td(zz)], [0 ud(zz)]);
        hold on
        plot(td(zz),ud(zz),'o');
    end
    ax = axis;
    axis([0 t(end) min(min(ud)) max(max(ud))]);
    xlabel('Time','Interpreter','Latex')
    ylabel('Mean DT control inputs','Interpreter','Latex');
else if(nouc==0)
        h(3) = figure;
        plot(t,uc)
        ax = axis;
        axis([0 t(end) min(min(uc)) max(max(uc))]);
        xlabel('Time','Interpreter','Latex')
        ylabel('Mean CT control inputs','Interpreter','Latex');
    else if (noud==0)
            h(3) = figure;
            for(zz=1:length(td))
                plot([td(zz)  td(zz)], [0 ud(zz)]);
                hold on
                plot(td(zz),ud(zz),'o');
            end
            ax = axis;
            axis([0 t(end) min(min(ud)) max(max(ud))]);
            xlabel('Time','Interpreter','Latex')
            ylabel('Mean DT control inputs','Interpreter','Latex');
        end
    end
end

return
end

function out = flowTV(t,x)
global simstruct

Af = simstruct.Af; 
T = simstruct.domain;

out = Af(min([T t]))*x;
end

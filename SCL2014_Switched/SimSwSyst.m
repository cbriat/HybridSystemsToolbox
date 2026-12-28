function [t,x,h,u] = SimSwSyst(A,x0,seqT,options)
global simstruct

N = size(A,2);
for(i=1:N)
    issym(i) = length(symvar(sym(A{i})));
    if(issym(i)==0)
        sys{i} = ss(double(A{i}),[],eye(size(A{i},1)),[]);
    else
        simstruct.Af{i} = inline(A{i},'tau');
        simstruct.domain(i) = options.domain(i);
    end
    if(isfield(options,'K'))
        Kf{i} = inline(options.K{i});
        nou = 0;
    else
        Kf{i} = inline(sym(zeros(1,size(A{1},1))));
        nou = 1;
    end   
end
x0loc = x0;


t = [];
x = [];
u = [];
idx = [1];
mode(1) = seqT(1,2);
tmode(1) = 0;
for(i=1:length(seqT))   
    k = seqT(i,2);
    T = seqT(i,1);
    if(i>1)
        mode(i) = seqT(i,2);
        tmode(i) = t(end);
    end
    
    gu = [];
    if(issym(k)==0)
        [tempx,tempt,~] = initial(sys{k},x0loc,T);
        gu = tempx*Kf{k}(0)';
    else
        [tempt,tempx] = ode45(@(t,x) flowTV(t,x,k),[0 T],x0loc);
        
        for(ii=1:length(tempt))
            gu = [gu; (tempx(ii,:)*Kf{k}(min([tempt(ii) simstruct.domain(k)]))')];
        end
    end
    
    
    if(i==1)
        t = [t;tempt];
    else
        t = [t;t(end)+tempt];
    end
%     gu
%     pause
    x = [x;tempx];
    u = [u;gu];      
    idx = [idx;length(t)];
    x0loc = x(end,:);%*J';
end

h(1) = figure;
plot(t,x)
% for(i=1:length(idx)-1)    
%     if(i==1)
%         plot(t(idx(i):idx(i+1)),x(idx(i):idx(i+1),:));
%         ax = gca;
%         ax.ColorOrderIndex = 1;        
%     else
%         plot(t(idx(i):idx(i)+1),x(idx(i):idx(i)+1,:),'--');
%         ax = gca;
%         ax.ColorOrderIndex = 1;
%         
%         plot(t(idx(i)+1:idx(i+1)),x(idx(i)+1:idx(i+1),:))
%         ax = gca;
%         ax.ColorOrderIndex = 1;        
%     end
%     hold on
% end
ax = axis;
axis([0 t(end) min(min(x)) max(max(x))]);
xlabel('Time','Interpreter','Latex')
ylabel('States','Interpreter','Latex')

nh = 2;
if(nou==0)
h(2) = figure;
plot(t,u)
ax = axis;
axis([0 t(end) min(min(u)) max(max(u))]);
xlabel('Time','Interpreter','Latex')
ylabel('Control inputs','Interpreter','Latex');

nh = 3;
end

h(nh) = figure;
% stairs([0;cumsum(seqT(1:end-1,1))],seqT(1:end,2))
stairs([tmode t(end)], [mode mode(end)])
axis([0 t(end) min(seqT(:,2))-0.5 max(seqT(:,2))+0.5]);
xlabel('Time','Interpreter','Latex')
ylabel('Mode','Interpreter','Latex')


return
end

function out = flowTV(t,x,k)
global simstruct

Af = simstruct.Af{k}; 
T = simstruct.domain(k);

if(t>=T)
    out = Af(T)*x;
else
    out = Af(t)*x;    
end
end
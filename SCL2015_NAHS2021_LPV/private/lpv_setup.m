function S = lpv_setup(param)
% LPV_SETUP  Parses the description of the parameter set and of the parameter rates.
%
% S = lpv_setup(param) where param is a structure with the fields
%   vars          column vector of polynomial variables (pvar) for the parameters
%   box           N x 2 matrix [lower upper] of parameter bounds (optional)
%   ineq          cell array of polynomials g(rho) defining g(rho) >= 0 (optional)
%   eq            cell array of polynomials h(rho) defining h(rho) = 0 (optional)
%   rate          N x 2 matrix [lower upper] of bounds on the parameter derivatives (optional)
%   ratevertices  cell array of N x 1 vectors (numeric or polynomial in vars) whose
%                 convex hull contains the parameter derivative (optional)
% When neither rate nor ratevertices is given, the parameters are piecewise constant.
%
% The structure S contains the parameter variables rho, fresh variables rhop for the
% parameter value after a jump, the inequality and equality constraints in rho and in
% rhop, and the vertices mu of the set of parameter derivatives.

if(~isstruct(param) || ~isfield(param,'vars'))
    error('param must be a structure with at least the field vars');
end

rho = param.vars(:);
if(~isa(rho,'polynomial'))
    error('param.vars must be a vector of polynomial variables created with pvar');
end
N = length(rho);
names = cell(N,1);
for(i=1:N)
    if(~ispvar(rho(i)))
        error('param.vars must only contain polynomial variables created with pvar');
    end
    names{i} = char(rho(i).varname);
end
reserved = {'tau','lpv_s','lpv_x'};
if(any(ismember(names,reserved)) || any(strncmp(names,'lpv_rp',6)))
    error('The parameter variables cannot be named tau, lpv_s, lpv_x or lpv_rp*');
end

rhop = mpvar('lpv_rp',[N 1]);

g = {};
h = {};
if(isfield(param,'box') && ~isempty(param.box))
    box = param.box;
    if(any(size(box)~=[N 2]) || any(box(:,1)>box(:,2)))
        error('param.box must be an N x 2 matrix with box(i,1) <= box(i,2)');
    end
    for(i=1:N)
        if(box(i,1)==box(i,2))
            h{end+1} = rho(i)-box(i,1); %#ok<AGROW>
        else
            g{end+1} = (box(i,2)-rho(i))*(rho(i)-box(i,1)); %#ok<AGROW>
        end
    end
end
if(isfield(param,'ineq') && ~isempty(param.ineq))
    c = param.ineq; if(~iscell(c)), c = num2cell(c); end
    g = [g c(:)'];
end
if(isfield(param,'eq') && ~isempty(param.eq))
    c = param.eq; if(~iscell(c)), c = num2cell(c); end
    h = [h c(:)'];
end
if(isempty(g) && isempty(h))
    error('The parameter set must be bounded: give param.box, param.ineq or param.eq');
end

gp = cellfun(@(p) subs(polynomial(p),rho,rhop), g, 'UniformOutput', false);
hp = cellfun(@(p) subs(polynomial(p),rho,rhop), h, 'UniformOutput', false);

if(isfield(param,'ratevertices') && ~isempty(param.ratevertices))
    mu = param.ratevertices;
    if(~iscell(mu)), error('param.ratevertices must be a cell array of N x 1 vectors'); end
    for(j=1:length(mu))
        if(numel(mu{j})~=N), error('Each element of param.ratevertices must have N entries'); end
        mu{j} = mu{j}(:);
    end
    constant = false;
elseif(isfield(param,'rate') && ~isempty(param.rate))
    rate = param.rate;
    if(any(size(rate)~=[N 2]) || any(rate(:,1)>rate(:,2)))
        error('param.rate must be an N x 2 matrix with rate(i,1) <= rate(i,2)');
    end
    % vertices of the box of parameter derivatives
    nv = 2^N;
    mu = cell(1,nv);
    for(j=1:nv)
        b = bitget(j-1,1:N);
        v = zeros(N,1);
        for(i=1:N)
            v(i) = rate(i,1+b(i));
        end
        mu{j} = v;
    end
    constant = all(rate(:)==0);
    if(constant), mu = {zeros(N,1)}; end
else
    mu = {zeros(N,1)};
    constant = true;
end

S.rho = rho;
S.rhop = rhop;
S.names = names;
S.N = N;
S.g = g;
S.h = h;
S.gp = gp;
S.hp = hp;
S.mu = mu;
S.constant = constant;
end

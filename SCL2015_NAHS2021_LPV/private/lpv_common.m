function [d,dg,eps,sopts] = lpv_common(d,opt,mats)
% LPV_COMMON  Checks the degree, reads the options and chooses the degree of the
% multipliers. mats is a cell array of the system matrices (numeric or polynomial).

if((round(d)~=d) || (d<1))
    error('d must be a positive integer');
end
if(nargin<2 || isempty(opt)), opt = struct(); end

if(isfield(opt,'eps')), eps = opt.eps; else, eps = 1e-3; end

% Degree of the system matrices in the parameters and the timer
degA = 0;
for(i=1:length(mats))
    if(isa(mats{i},'polynomial'))
        D = mats{i}.degmat;
        if(~isempty(D)), degA = max(degA,full(max(sum(D,2)))); end
    end
end

if(isfield(opt,'dmult'))
    dg = opt.dmult;
else
    % Even degree, at least d, large enough to balance the products with the system matrices
    dg = max(d,d+degA-1);
    dg = dg + mod(dg,2);
end

sopts = struct();
if(isfield(opt,'solver')), sopts.solver = opt.solver; end
end

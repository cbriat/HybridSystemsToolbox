function prog = lpv_psd(prog,M,vars,g,h,dg)
% LPV_PSD  Adds to the SOS program the constraint that the symmetric polynomial matrix M
% is positive semidefinite on the set {g{i} >= 0, h{j} = 0}.
%
% The constraint is relaxed, using Putinar's Positivstellensatz, into
%     M - sum_i G_i*g{i} - sum_j H_j*h{j} is an SOS matrix
% where the G_i are SOS matrices and the H_j are symmetric polynomial matrices. The
% multipliers are polynomials of degree dg in the variables vars.

n = size(M,1);
Z = monomials(vars,0:dg);
for(i=1:length(g))
    [prog,G] = sospolymatrixvar(prog,Z,[n n],'symmetric');
    prog = sosmatrixineq(prog,G,'quadraticMineq');
    M = M - G*g{i};
end
for(j=1:length(h))
    [prog,H] = sospolymatrixvar(prog,Z,[n n],'symmetric');
    M = M - H*h{j};
end
prog = sosmatrixineq(prog,M,'quadraticMineq');
end

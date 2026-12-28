function D = lpv_drho(P,S,mu)
% LPV_DRHO  Returns sum_i dP/drho_i * mu(i), the derivative of P along the parameter
% direction mu (numeric or polynomial vector).

D = 0*P;
for(i=1:S.N)
    if(isnumeric(mu(i)) && mu(i)==0), continue; end
    D = D + diff(P,S.rho(i))*mu(i);
end
end

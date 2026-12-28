function f = lpv_polyfun(P,names)
% LPV_POLYFUN  Returns a function handle f such that f(v) is the value of the polynomial
% matrix P when the variables listed in the cell array names take the values in the
% vector v (same order). Variables of P that are not in names are not allowed.

if(isnumeric(P))
    M = P;
    f = @(v) M;
    return
end
P = polynomial(P);
[tf,loc] = ismember(P.varname,names);
if(~all(tf))
    error('The polynomial depends on variables other than %s', strjoin(names,', '));
end
D = full(P.degmat);
C = full(P.coefficient);
md = P.matdim;
loc = loc(:)';
f = @(v) reshape(prod(reshape(v(loc),1,[]).^D,2).'*C, md);
end

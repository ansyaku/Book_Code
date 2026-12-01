function fit = ml_estimate(nll, start, names)
%ML_ESTIMATE Pengganti modul MAXLIK GAUSS (padanan optim(..., "BFGS") di R).
%   nll   : handle fungsi -sum(loglik)
%   start : nilai awal
%   names : label parameter (cellstr)
%   Memakai fminunc (quasi-Newton/BFGS); galat baku dari invers Hessian
%   numerik di titik optimum.
opts = optimoptions('fminunc', 'Algorithm', 'quasi-newton', ...
    'Display', 'off', 'FiniteDifferenceType', 'central', ...
    'OptimalityTolerance', 1e-10, 'StepTolerance', 1e-14, ...
    'FunctionTolerance', 1e-14, ...
    'MaxIterations', 5000, 'MaxFunctionEvaluations', 1e6);
[b, fval, exitflag] = fminunc(nll, start(:), opts);
if exitflag <= 0
    warning('fminunc belum konvergen (exitflag %d)', exitflag);
end
H  = num_hessian(nll, b);
V  = inv(H);
se = sqrt(diag(V));
z  = b ./ se;
p  = erfc(abs(z) / sqrt(2));          % = 2*(1 - Phi(|z|))
fit.coef     = b;
fit.table    = table(b, se, z, p, 'VariableNames', ...
                     {'Estimate', 'StdError', 'z', 'p'}, 'RowNames', names(:));
fit.logLik   = -fval;
fit.vcov     = V;
fit.start    = start(:);
fit.exitflag = exitflag;
end

function fit = gamma_fit(y, x1, x2, opts)
%GAMMA_FIT Estimasi ML Gamma PDF Model (pengganti MAXLIK GAUSS).
%   fit = gamma_fit(y, x1)          % nu konstan
%   fit = gamma_fit(y, x1, x2)      % nu bervariasi, link log
%   Hasil: struct coef, table, logLik, vcov, start, exitflag, entropy.
arguments
    y double
    x1
    x2 = []
    opts.Start double = []
end
y = y(:);
[X1, n1] = as_design(x1, numel(y), 'x1');
[X2, n2] = as_design(x2, numel(y), 'x2');
start = opts.Start;
if isempty(start), start = gamma_strts(y, X1, X2); end

nll   = @(b) -sum(gamma_loglik(b, y, X1, X2));
names = [prefix_names('lnmu', n1), prefix_names('lnnu', n2)];
fit   = ml_estimate(nll, start, names);
fit.entropy = gamma_entropy(fit.coef, y, X1, X2);
end

function fit = normal_fit(y, x1, x2, opts)
%NORMAL_FIT Estimasi ML Normal PDF Model (pengganti MAXLIK GAUSS).
%   fit = normal_fit(y, x1)                 % varians homogen
%   fit = normal_fit(y, x1, x2)             % varians heterogen, link log
%   fit = normal_fit(y, x1, x2, Start=b0)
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
if isempty(start), start = normal_strts(y, X1, X2); end

nll   = @(b) -sum(normal_loglik(b, y, X1, X2));
names = [prefix_names('mu', n1), prefix_names('lnsig2', n2)];
fit   = ml_estimate(nll, start, names);
fit.entropy = normal_entropy(fit.coef, y, X1, X2);
end

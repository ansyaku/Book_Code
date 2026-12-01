function fit = mnl_fit(yvec, x, opts)
%MNL_FIT Estimasi ML Multinomial PF Model (pengganti MAXLIK GAUSS).
%   fit = mnl_fit(yvec, x)
%   yvec: bilangan bulat 1..J atau categorical (kategori terakhir = acuan).
%   x: matriks/table dengan kolom pertama = 1.
arguments
    yvec
    x
    opts.Start double = []
end
[yvec, ~, h] = mnl_y(yvec);
[X, xn] = as_design(x, numel(yvec), 'x');
start = opts.Start;
if isempty(start), start = mnl_strts(yvec, X); end

nll   = @(b) -sum(mnl_loglik(b, yvec, X));
names = {};
for j = 1:h
    names = [names, prefix_names(sprintf('cat%d', j), xn)]; %#ok<AGROW>
end
fit = ml_estimate(nll, start, names);
fit.entropy = mnl_entropy(fit.coef, yvec, X);
end

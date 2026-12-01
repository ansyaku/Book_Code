function fit = bvn_fit(y1, y2, x1, x2, x3, x4, x5, opts)
%BVN_FIT Estimasi ML Bivariate Normal PDF Model (pengganti MAXLIK GAUSS).
%   fit = bvn_fit(y1, y2, x1, x2)                    % varians & rho konstan
%   fit = bvn_fit(y1, y2, x1, x2, x3, x4, x5)
%   fit = bvn_fit(..., EstimateRho=false)            % rho = 0 (corparm >= 1)
%   x3..x5 = [] berarti konstanta saja.
arguments
    y1 double
    y2 double
    x1
    x2
    x3 = []
    x4 = []
    x5 = []
    opts.EstimateRho (1,1) logical = true
    opts.Start double = []
end
y1 = y1(:); y2 = y2(:);
[X, nm] = bvn_designs(numel(y1), x1, x2, x3, x4, x5);
er = opts.EstimateRho;
start = opts.Start;
if isempty(start)
    start = bvn_strts(y1, y2, X{:}, EstimateRho = er);
end

nll = @(b) -sum(bvn_loglik(b, y1, y2, X{:}, EstimateRho = er));
names = [prefix_names('mu1', nm{1}), prefix_names('mu2', nm{2}), ...
         prefix_names('lnsig2_1', nm{3}), prefix_names('lnsig2_2', nm{4})];
if er, names = [names, prefix_names('rho', nm{5})]; end
fit = ml_estimate(nll, start, names);
fit.entropy = bvn_entropy(fit.coef, y1, y2, X{:}, EstimateRho = er);
end

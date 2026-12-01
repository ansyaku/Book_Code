function svs = bvn_strts(y1, y2, x1, x2, x3, x4, x5, opts)
%BVN_STRTS Nilai awal Bivariate Normal PDF Model (proc strts, hlm. 78-82).
%   mu1 = x1'b1, mu2 = x2'b2, sigma2_1 = exp(x3'b3), sigma2_2 = exp(x4'b4),
%   rho = (exp(x5'b5)-1)/(exp(x5'b5)+1).  Urutan b: b1|b2|b3|b4|b5.
%   EstimateRho = true  <=> corparm < 1 di GAUSS; false <=> rho = 0.
arguments
    y1 double
    y2 double
    x1
    x2
    x3 = []
    x4 = []
    x5 = []
    opts.EstimateRho (1,1) logical = true
end
y1 = y1(:); y2 = y2(:);
obs = numel(y1);
X = bvn_designs(obs, x1, x2, x3, x4, x5);

xy1 = X{1}' * y1; xy2 = X{2}' * y2;
bols1 = (X{1}' * X{1}) \ xy1;
bols2 = (X{2}' * X{2}) \ xy2;
sigsq1 = (y1' * y1 - xy1' * bols1) / obs;
sigsq2 = (y2' * y2 - xy2' * bols2) / obs;
r1 = y1 - X{1} * bols1; r2 = y2 - X{2} * bols2;
corr = (r1' * r2 / obs) / sqrt(sigsq1 * sigsq2);

svs = [bols1; bols2;
       log(sigsq1); zeros(size(X{3}, 2) - 1, 1);
       log(sigsq2); zeros(size(X{4}, 2) - 1, 1)];
if opts.EstimateRho
    svs = [svs; log((1 + corr) / (1 - corr)); zeros(size(X{5}, 2) - 1, 1)];
end
end

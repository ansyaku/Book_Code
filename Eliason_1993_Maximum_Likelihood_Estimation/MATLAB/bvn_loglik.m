function ll = bvn_loglik(b, y1, y2, x1, x2, x3, x4, x5, opts)
%BVN_LOGLIK Log-likelihood per observasi, Bivariate Normal PDF Model (proc loglik).
arguments
    b double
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
X  = bvn_designs(numel(y1), x1, x2, x3, x4, x5);
L  = bvn_links(b, X, opts.EstimateRho);
ll = bvn_logdens(y1, y2, L.mu1, L.mu2, L.sigsq1, L.sigsq2, L.corr);
end

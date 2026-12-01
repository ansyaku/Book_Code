function e = bvn_entropy(b, y1, y2, x1, x2, x3, x4, x5, opts)
%BVN_ENTROPY Ukuran berbasis entropi, Bivariate Normal PDF Model (proc entropy).
%   Model nol: rata-rata, varians (ML) dan korelasi sampel.
%   (Komentar GAUSS menyebut "Gamma Model" -- salah salin; 'sume' di akhir
%    GAUSS = salah ketik untuk 'sumc'.)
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
obs = numel(y1);
X  = bvn_designs(obs, x1, x2, x3, x4, x5);

s1 = sum(y1); s2 = sum(y2);
yy1 = y1' * y1; yy2 = y2' * y2; y1y2 = y1' * y2;
cor0  = (y1y2 - s1 * s2 / obs) / sqrt((yy1 - s1^2 / obs) * (yy2 - s2^2 / obs));
y1var = (yy1 - s1^2 / obs) / obs;
y2var = (yy2 - s2^2 / obs) / obs;
lp0 = bvn_logdens(y1, y2, s1 / obs, s2 / obs, y1var, y2var, cor0);
sst = -sum(lp0);

L = bvn_links(b, X, opts.EstimateRho);
lphat = bvn_logdens(y1, y2, L.mu1, L.mu2, L.sigsq1, L.sigsq2, L.corr);

e = entropy_struct(sst, -sum(lphat), sum(lphat - lp0));
end

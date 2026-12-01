function e = gamma_entropy(b, y, x1, x2)
%GAMMA_ENTROPY Ukuran berbasis entropi, Gamma PDF Model (proc entropy).
%
%   CATATAN KOREKSI: di GAUSS tertulis
%     nu0 = obs./((yy0./(ybar.^2)) - (2.*obs) + (obs.^2))
%   Penyebut seharusnya sum((y-ybar)^2)/ybar^2 = yy0/ybar^2 - obs.
%   Suku "obs.^2" salah ketik. Di sini: nu0 = obs / (yy0/ybar^2 - obs).
arguments
    b double
    y double
    x1
    x2 = []
end
y   = y(:); b = b(:);
obs = numel(y);
x1  = as_design(x1, obs, 'x1');
x2  = as_design(x2, obs, 'x2');
k1  = size(x1, 2);

yy0  = y' * y;
ybar = mean(y);
nu0  = obs / (yy0 / ybar^2 - obs);
lp0  = -gammaln(nu0) + nu0 * log(nu0) - nu0 * log(ybar) + (nu0 - 1) * log(y) - (nu0 / ybar) * y;
sst  = -sum(lp0);

mu    = exp(x1 * b(1:k1));
nu    = exp(x2 * b(k1+1:end));
lphat = -gammaln(nu) + nu .* log(nu) - nu .* log(mu) + (nu - 1) .* log(y) - (nu ./ mu) .* y;

e = entropy_struct(sst, -sum(lphat), sum(lphat - lp0));
end

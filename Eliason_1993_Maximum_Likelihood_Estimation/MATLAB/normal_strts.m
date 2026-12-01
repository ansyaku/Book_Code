function b = normal_strts(y, x1, x2)
%NORMAL_STRTS Nilai awal Normal PDF Model dari OLS (proc strts, hlm. 68-71).
%   y_i ~ Normal(mu_i, sigma2_i),  mu_i = x1_i'*beta,  sigma2_i = exp(x2_i'*gamma)
%   x1, x2: matriks desain dengan kolom pertama = 1; x2 = [] -> konstanta saja.
arguments
    y double
    x1
    x2 = []
end
y   = y(:);
obs = numel(y);
x1  = as_design(x1, obs, 'x1');
x2  = as_design(x2, obs, 'x2');

xx = x1' * x1;                 % moment(x1,1)
xy = x1' * y;
yy = y' * y;                   % moment(y,1)

bols   = xx \ xy;              % solpd(xy,xx)
sigsqo = (yy - xy' * bols) / obs;

b = [bols; log(sigsqo); zeros(size(x2, 2) - 1, 1)];
end

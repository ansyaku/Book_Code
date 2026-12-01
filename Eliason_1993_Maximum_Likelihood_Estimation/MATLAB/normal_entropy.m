function e = normal_entropy(b, y, x1, x2)
%NORMAL_ENTROPY Ukuran berbasis entropi, Normal PDF Model (proc entropy).
%   b = estimasi FINAL. Hasil: struct sst, sse, ssm, rent.
%
%   CATATAN KOREKSI: di GAUSS tertulis
%     ybar = meanc(y); yvar = (moment(y,1) - (ybar.^2)./obs)./obs
%   Karena ybar adalah RATA-RATA (bukan jumlah), rumus itu salah. Yang
%   dimaksud adalah varians ML: yvar = (y'y - obs*ybar^2)/obs.
%   Densitas dihitung dalam skala log supaya tidak underflow.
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

ybar = mean(y);
yvar = (y' * y - obs * ybar^2) / obs;
lp0  = -0.5 * log(2 * pi * yvar) - 0.5 * (y - ybar).^2 / yvar;
sst  = -sum(lp0);

mu    = x1 * b(1:k1);
sigsq = exp(x2 * b(k1+1:end));
lphat = -0.5 * log(2 * pi * sigsq) - 0.5 * (y - mu).^2 ./ sigsq;

e = entropy_struct(sst, -sum(lphat), sum(lphat - lp0));
end

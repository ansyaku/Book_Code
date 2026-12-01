function b = gamma_strts(y, x1, x2)
%GAMMA_STRTS Nilai awal Gamma PDF Model (proc strts, hlm. 71-74).
%   y_i ~ Gamma(mean = mu_i, shape = nu_i), y_i > 0
%   mu_i = exp(x1_i'*beta),  nu_i = exp(x2_i'*gamma)
%   OLS pada ln(y), lalu nu dari momen (nu = 1/CV^2).
%   Catatan: di GAUSS 'sigsq' dipakai tanpa diinisialisasi; di sini mulai dari 0.
arguments
    y double
    x1
    x2 = []
end
y = y(:);
if any(y <= 0), error('Model Gamma butuh y > 0'); end
obs = numel(y);
x1  = as_design(x1, obs, 'x1');
x2  = as_design(x2, obs, 'x2');

bols  = (x1' * x1) \ (x1' * log(y));
mu    = exp(x1 * bols);
sigsq = sum(((y - mu) ./ mu).^2);       % jumlah kuadrat CV
nuc   = obs / sigsq;

b = [bols; log(nuc); zeros(size(x2, 2) - 1, 1)];
end

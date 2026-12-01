function ll = gamma_loglik(b, y, x1, x2)
%GAMMA_LOGLIK Log-likelihood per observasi, Gamma PDF Model (proc loglik).
%   f(y) = (nu/mu)^nu * y^(nu-1) * exp(-nu*y/mu) / Gamma(nu)
%   gammaln(nu) dipakai sebagai pengganti ln(gamma(nu)) (tidak overflow).
arguments
    b double
    y double
    x1
    x2 = []
end
y  = y(:); b = b(:);
x1 = as_design(x1, numel(y), 'x1');
x2 = as_design(x2, numel(y), 'x2');
k1 = size(x1, 2);

mu = exp(x1 * b(1:k1));
nu = exp(x2 * b(k1+1:end));

ll = -gammaln(nu) + nu .* log(nu) - nu .* log(mu) + (nu - 1) .* log(y) - (nu ./ mu) .* y;
end

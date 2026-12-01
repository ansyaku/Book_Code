function ll = normal_loglik(b, y, x1, x2)
%NORMAL_LOGLIK Log-likelihood per observasi, Normal PDF Model (proc loglik).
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

mu    = x1 * b(1:k1);
sigsq = exp(x2 * b(k1+1:end));

ll = -0.5 * (log(2 * pi * sigsq) + (y - mu).^2 ./ sigsq);
end

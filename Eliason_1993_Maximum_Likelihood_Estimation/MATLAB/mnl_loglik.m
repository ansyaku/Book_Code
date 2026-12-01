function ll = mnl_loglik(b, yvec, x)
%MNL_LOGLIK Log-likelihood per observasi, Multinomial PF Model (proc loglik).
%   P(y=j) = exp(x'b_j) / (1 + sum_{k<J} exp(x'b_k)),  P(y=J) = 1/(1 + ...)
%   Dihitung dengan log-sum-exp (identik dengan ln(p).*y di GAUSS, tanpa NaN).
[yvec, ~, h] = mnl_y(yvec);
x  = double(x);
n  = size(x, 1);
bm = reshape(b, size(x, 2), h);           % reshape(b,h,kh)'

eta = [x * bm, zeros(n, 1)];              % kategori J: eta = 0
m   = max(eta, [], 2);
lse = m + log(sum(exp(eta - m), 2));
lp  = eta - lse;                          % ln P(y=j), n x J
ll  = lp(sub2ind(size(lp), (1:n)', yvec));
end

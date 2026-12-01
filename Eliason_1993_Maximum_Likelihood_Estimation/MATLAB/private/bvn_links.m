function L = bvn_links(b, X, estimateRho)
%BVN_LINKS Pecah b menjadi mu1, mu2, sigsq1, sigsq2, corr (k1..k5 kumulatif).
b = b(:);
k = cumsum(cellfun(@(m) size(m, 2), X));
if estimateRho
    e5 = exp(X{5} * b(k(4)+1:k(5)));
else
    e5 = 1;
end
L.mu1    = X{1} * b(1:k(1));
L.mu2    = X{2} * b(k(1)+1:k(2));
L.sigsq1 = exp(X{3} * b(k(2)+1:k(3)));
L.sigsq2 = exp(X{4} * b(k(3)+1:k(4)));
L.corr   = (e5 - 1) ./ (e5 + 1);
end

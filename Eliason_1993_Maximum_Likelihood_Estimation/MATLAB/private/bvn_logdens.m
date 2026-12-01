function ld = bvn_logdens(y1, y2, mu1, mu2, s1, s2, r)
%BVN_LOGDENS Log densitas bivariat normal (rumus lnl GAUSS).
z1 = (y1 - mu1) ./ sqrt(s1);
z2 = (y2 - mu2) ./ sqrt(s2);
ld = -log(2 * pi * sqrt(s1 .* s2 .* (1 - r.^2))) ...
     + (-1 ./ (2 * (1 - r.^2))) .* (z1.^2 - 2 * r .* z1 .* z2 + z2.^2);
end

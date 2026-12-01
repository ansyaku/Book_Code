%% Bivariate Normal PDF Model -- contoh + self-test
%  (padanan Rscript 04_bivariate_normal_pdf.R)
rng(4)
n = 3000;
z = randn(n, 1); w = rand(n, 1);
on = ones(n, 1);
x1 = table(on, z, 'VariableNames', {'const', 'z'});
x2 = table(on, w, 'VariableNames', {'const', 'w'});
x3 = x2; x4 = []; x5 = x2;
btrue = [1; 2;  -1; 0.5;  0; 1;  0.3;  0.4; 1.2];
s1 = exp(0 + 1 * w); s2 = exp(0.3); r = tanh((0.4 + 1.2 * w) / 2);
e1 = randn(n, 1); e2 = r .* e1 + sqrt(1 - r.^2) .* randn(n, 1);
y1 = 1 + 2 * z + sqrt(s1) .* e1;
y2 = -1 + 0.5 * w + sqrt(s2) * e2;

fit = bvn_fit(y1, y2, x1, x2, x3, x4, x5);
print_fit(fit)

ok('parameter sebenarnya dalam 3 SE', abs(fit.coef - btrue) < 3 * sqrt(diag(fit.vcov)));

% Cek densitas dengan faktorisasi f(y1,y2) = f(y1) f(y2|y1)
X1 = [on z]; X2 = [on w];
b  = fit.coef;
L  = bvn_links(b, bvn_designs(n, X1, X2, X2, [], X2), true);
ref = log(normpdf(y1, L.mu1, sqrt(L.sigsq1))) + ...
      log(normpdf(y2, L.mu2 + L.corr .* sqrt(L.sigsq2 ./ L.sigsq1) .* (y1 - L.mu1), ...
                  sqrt(L.sigsq2 .* (1 - L.corr.^2))));
ok('loglik == f(y1)*f(y2|y1)', ...
   releq(sum(bvn_loglik(b, y1, y2, X1, X2, X2, [], X2)), sum(ref)));

% Regresor sama + varians/korelasi konstan -> beta = OLS per persamaan
f0 = bvn_fit(y1, y2, X1, X1);
c1 = X1 \ y1; c2 = X1 \ y2;
r1 = y1 - X1 * c1; r2 = y2 - X1 * c2;
ok('beta == OLS per persamaan', releq(f0.coef(1:4), [c1; c2], 1e-5));
ok('rho == korelasi residual', ...
   releq(tanh(f0.coef(7) / 2), (r1' * r2) / sqrt((r1' * r1) * (r2' * r2)), 1e-5));

% Model tanpa rho (corparm >= 1) == dua regresi normal terpisah
f1 = bvn_fit(y1, y2, X1, X2, X2, [], EstimateRho = false);
c  = f1.coef;
ok('EstimateRho=false == dua regresi normal terpisah (logLik)', ...
   releq(f1.logLik, sum(log(normpdf(y1, X1 * c(1:2), sqrt(exp(X2 * c(5:6)))))) + ...
                    sum(log(normpdf(y2, X2 * c(3:4), sqrt(exp(c(7))))))));

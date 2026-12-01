%% Gamma PDF Model -- contoh + self-test (padanan Rscript 02_gamma_pdf.R)
rng(2)
n  = 2000;
z  = randn(n, 1); w = rand(n, 1);
x1 = table(ones(n, 1), z, 'VariableNames', {'const', 'z'});
x2 = table(ones(n, 1), w, 'VariableNames', {'const', 'w'});
mu = exp(0.5 + 0.8 * z); nu = exp(0.3 + 1.2 * w);
y  = gamrnd(nu, mu ./ nu);                 % shape = nu, scale = mu/nu

fit = gamma_fit(y, x1, x2);
print_fit(fit)

X1 = [ones(n, 1) z]; X2 = [ones(n, 1) w];
b  = fit.coef;
nuh = exp(X2 * b(3:4)); muh = exp(X1 * b(1:2));
ok('loglik == sum(log(gampdf))', ...
   releq(sum(gamma_loglik(b, y, X1, X2)), sum(log(gampdf(y, nuh, muh ./ nuh)))));
ok('parameter sebenarnya (0.5, 0.8, 0.3, 1.2) dalam 3 SE', ...
   abs(b - [0.5; 0.8; 0.3; 1.2]) < 3 * sqrt(diag(fit.vcov)));
f0 = gamma_fit(y, X1);                     % nu konstan -> beta == GLM Gamma(log)
g  = fitglm(z, y, 'Distribution', 'gamma', 'Link', 'log');
ok('beta == fitglm(gamma, log) kalau x2 hanya konstanta', ...
   releq(f0.coef(1:2), g.Coefficients.Estimate, 1e-5));

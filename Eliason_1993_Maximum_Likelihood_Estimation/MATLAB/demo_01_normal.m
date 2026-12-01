%% Normal PDF Model -- contoh + self-test (padanan Rscript 01_normal_pdf.R)
rng(1)
n  = 2000;
z  = randn(n, 1); w = rand(n, 1);
x1 = table(ones(n, 1), z, 'VariableNames', {'const', 'z'});
x2 = table(ones(n, 1), w, 'VariableNames', {'const', 'w'});
y  = 1 + 2 * z + sqrt(exp(-0.5 + 1.5 * w)) .* randn(n, 1);

fit = normal_fit(y, x1, x2);
print_fit(fit)

X1 = [ones(n, 1) z]; X2 = [ones(n, 1) w];
b  = fit.coef;
ok('loglik == sum(log(normpdf))', ...
   releq(sum(normal_loglik(b, y, X1, X2)), ...
         sum(log(normpdf(y, X1 * b(1:2), sqrt(exp(X2 * b(3:4))))))));
ok('parameter sebenarnya (1, 2, -0.5, 1.5) dalam 3 SE', ...
   abs(b - [1; 2; -0.5; 1.5]) < 3 * sqrt(diag(fit.vcov)));
f0   = normal_fit(y, X1);                % varians homogen -> sama dengan OLS
bols = X1 \ y;
ok('beta == OLS kalau x2 hanya konstanta', releq(f0.coef(1:2), bols, 1e-5));
ok('sigma2 == RSS/n kalau x2 hanya konstanta', ...
   releq(exp(f0.coef(3)), sum((y - X1 * bols).^2) / n, 1e-5));
ok('rent di antara 0 dan 1', fit.entropy.rent > 0 && fit.entropy.rent < 1);

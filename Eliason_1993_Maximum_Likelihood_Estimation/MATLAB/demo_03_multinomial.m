%% Multinomial PF Model -- contoh + self-test (padanan Rscript 03_multinomial_pf.R)
rng(3)
n = 3000;
z = randn(n, 1); w = double(rand(n, 1) < 0.4);
x = table(ones(n, 1), z, w, 'VariableNames', {'const', 'z', 'w'});
X = [ones(n, 1) z w];
Btrue = [ 0.5 -0.3;                        % kolom 1: kategori 1 vs 3
          1.0 -0.8;                        % kolom 2: kategori 2 vs 3
         -0.5  1.0];
P    = mnl_prob(Btrue(:), X);
yvec = sum(rand(n, 1) > cumsum(P, 2), 2) + 1;

fit = mnl_fit(yvec, x);
print_fit(fit)

b = fit.coef;
Ph = mnl_prob(b, X);
ok('loglik == sum(log P[y])', ...
   releq(sum(mnl_loglik(b, yvec, X)), sum(log(Ph(sub2ind(size(Ph), (1:n)', yvec))))));
ok('parameter sebenarnya dalam 3 SE', abs(b - Btrue(:)) < 3 * sqrt(diag(fit.vcov)));
yb = 2 - (yvec == 1);                      % J = 2 -> logit biner
fb = mnl_fit(yb, X);
g  = fitglm([z w], yvec == 1, 'Distribution', 'binomial');
ok('J=2 sama dengan fitglm(binomial)', releq(fb.coef, g.Coefficients.Estimate, 1e-5));
Bm = mnrfit([z w], yvec);                  % acuan = kategori terakhir
ok('J=3 sama dengan mnrfit', releq(b, Bm(:), 1e-4));

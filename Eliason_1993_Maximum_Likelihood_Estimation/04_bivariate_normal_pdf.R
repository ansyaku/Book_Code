## =====================================================================
## The Bivariate Normal PDF Model  (terjemahan R dari Appendix GAUSS,
## hlm. 78-82)
##
##   (y1_i, y2_i) ~ BVN(mu1_i, mu2_i, sigma2_1i, sigma2_2i, rho_i)
##   mu1      = x1' b1                   (identitas)
##   mu2      = x2' b2                   (identitas)
##   sigma2_1 = exp(x3' b3)              (log)
##   sigma2_2 = exp(x4' b4)              (log)
##   rho      = (exp(x5'b5)-1)/(exp(x5'b5)+1) = tanh(x5'b5 / 2)
##
## Urutan parameter b: b1 | b2 | b3 | b4 | b5 (b5 hanya kalau estimate_rho).
##
## Isi:
##   bvn_strts()   = proc strts
##   bvn_loglik()  = proc loglik
##   bvn_entropy() = proc entropy
##   bvn_fit()     = pengganti modul MAXLIK GAUSS (pakai optim)
##
## estimate_rho = TRUE  <=>  global GAUSS 'corparm < 1' (korelasi diestimasi)
## estimate_rho = FALSE <=>  corparm >= 1 (rho = 0, x5 diabaikan)
##
## Konvensi: x1..x5 matriks dengan kolom pertama = 1; NULL = konstanta saja.
## Di GAUSS semua data digabung ke satu matriks x = y1~y2~x1~...~x5 lalu
## dipotong lagi pakai k1..k5; di R matriks-matriksnya dikirim langsung,
## jadi pemotongan kolom itu (yang di GAUSS juga ada salah ketik
## 'x[.,k1+1,cols(x)]' -> seharusnya 'x[.,k1+1:cols(x)]') tidak perlu.
## =====================================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

.as_design <- function(x, n) {
  if (is.null(x)) return(matrix(1, n, 1, dimnames = list(NULL, "(Intercept)")))
  x <- as.matrix(x)
  if (nrow(x) != n) stop("Jumlah baris matriks desain tidak sama dengan length(y)")
  x
}

.bvn_designs <- function(n, x1, x2, x3, x4, x5)
  list(x1 = .as_design(x1, n), x2 = .as_design(x2, n), x3 = .as_design(x3, n),
       x4 = .as_design(x4, n), x5 = .as_design(x5, n))

## Memecah b menjadi mu1, mu2, sigsq1, sigsq2, corr (k1..k5 kumulatif)
.bvn_links <- function(b, X, estimate_rho) {
  k1 <- ncol(X$x1); k2 <- k1 + ncol(X$x2); k3 <- k2 + ncol(X$x3)
  k4 <- k3 + ncol(X$x4); k5 <- k4 + ncol(X$x5)
  e5 <- if (estimate_rho) as.vector(exp(X$x5 %*% b[(k4 + 1):k5])) else 1
  list(mu1    = as.vector(X$x1 %*% b[1:k1]),
       mu2    = as.vector(X$x2 %*% b[(k1 + 1):k2]),
       sigsq1 = as.vector(exp(X$x3 %*% b[(k2 + 1):k3])),
       sigsq2 = as.vector(exp(X$x4 %*% b[(k3 + 1):k4])),
       corr   = (e5 - 1) / (e5 + 1))
}

## log densitas bivariat normal (rumus lnl GAUSS)
.bvn_logdens <- function(y1, y2, mu1, mu2, s1, s2, r) {
  z1 <- (y1 - mu1) / sqrt(s1)
  z2 <- (y2 - mu2) / sqrt(s2)
  -log(2 * pi * sqrt(s1 * s2 * (1 - r^2))) +
    (-1 / (2 * (1 - r^2))) * (z1^2 - 2 * r * z1 * z2 + z2^2)
}

## ---- proc strts ------------------------------------------------------
bvn_strts <- function(y1, y2, x1, x2, x3 = NULL, x4 = NULL, x5 = NULL,
                      estimate_rho = TRUE) {
  y1 <- as.vector(y1); y2 <- as.vector(y2)
  obs <- length(y1)
  X  <- .bvn_designs(obs, x1, x2, x3, x4, x5)

  xy1 <- crossprod(X$x1, y1); xy2 <- crossprod(X$x2, y2)
  bols1 <- solve(crossprod(X$x1), xy1)
  bols2 <- solve(crossprod(X$x2), xy2)
  sigsq1 <- (sum(y1^2) - sum(xy1 * bols1)) / obs
  sigsq2 <- (sum(y2^2) - sum(xy2 * bols2)) / obs
  mu1 <- as.vector(X$x1 %*% bols1)
  mu2 <- as.vector(X$x2 %*% bols2)
  corr <- (sum((y1 - mu1) * (y2 - mu2)) / obs) / sqrt(sigsq1 * sigsq2)

  svs <- c(bols1, bols2,
           log(sigsq1), rep(0, ncol(X$x3) - 1),
           log(sigsq2), rep(0, ncol(X$x4) - 1))
  if (estimate_rho)
    svs <- c(svs, log((1 + corr) / (1 - corr)), rep(0, ncol(X$x5) - 1))
  svs
}

## ---- proc loglik -----------------------------------------------------
bvn_loglik <- function(b, y1, y2, x1, x2, x3 = NULL, x4 = NULL, x5 = NULL,
                       estimate_rho = TRUE) {
  y1 <- as.vector(y1); y2 <- as.vector(y2)
  X  <- .bvn_designs(length(y1), x1, x2, x3, x4, x5)
  L  <- .bvn_links(b, X, estimate_rho)
  .bvn_logdens(y1, y2, L$mu1, L$mu2, L$sigsq1, L$sigsq2, L$corr)
}

## ---- proc entropy ----------------------------------------------------
## (Komentar GAUSS menyebut "Gamma Model" -- salah salin; ini model
##  bivariat normal. 'sume' di akhir GAUSS = salah ketik untuk 'sumc'.)
bvn_entropy <- function(b, y1, y2, x1, x2, x3 = NULL, x4 = NULL, x5 = NULL,
                        estimate_rho = TRUE) {
  y1 <- as.vector(y1); y2 <- as.vector(y2)
  obs <- length(y1)
  X  <- .bvn_designs(obs, x1, x2, x3, x4, x5)

  ## model nol: rata-rata, varians (ML) dan korelasi sampel
  s1 <- sum(y1); s2 <- sum(y2)
  yy1 <- sum(y1^2); yy2 <- sum(y2^2); y1y2 <- sum(y1 * y2)
  cor0 <- (y1y2 - s1 * s2 / obs) /
          sqrt((yy1 - s1^2 / obs) * (yy2 - s2^2 / obs))
  y1var <- (yy1 - s1^2 / obs) / obs
  y2var <- (yy2 - s2^2 / obs) / obs
  lp0 <- .bvn_logdens(y1, y2, s1 / obs, s2 / obs, y1var, y2var, cor0)
  sst <- -sum(lp0)

  L <- .bvn_links(b, X, estimate_rho)
  lphat <- .bvn_logdens(y1, y2, L$mu1, L$mu2, L$sigsq1, L$sigsq2, L$corr)

  ssm <- sum(lphat - lp0)
  sse <- -sum(lphat)
  c(sst = sst, sse = sse, ssm = ssm, rent = ssm / sst)
}

## ---- Estimasi ML -----------------------------------------------------
bvn_fit <- function(y1, y2, x1, x2, x3 = NULL, x4 = NULL, x5 = NULL,
                    estimate_rho = TRUE, start = NULL,
                    control = list()) {
  y1 <- as.vector(y1); y2 <- as.vector(y2)
  X  <- .bvn_designs(length(y1), x1, x2, x3, x4, x5)
  if (is.null(start))
    start <- bvn_strts(y1, y2, X$x1, X$x2, X$x3, X$x4, X$x5, estimate_rho)

  nll <- function(b) -sum(bvn_loglik(b, y1, y2, X$x1, X$x2, X$x3, X$x4, X$x5,
                                     estimate_rho))
  ctrl <- modifyList(list(maxit = 5000, reltol = 1e-12,
                          ndeps = rep(1e-5, length(start))), control)
  opt  <- optim(start, nll, method = "BFGS", hessian = TRUE, control = ctrl)
  if (opt$convergence != 0) warning("optim belum konvergen (kode ", opt$convergence, ")")

  lab <- function(pre, m) paste0(pre, ":", colnames(m) %||% paste0("v", seq_len(ncol(m))))
  nm <- c(lab("mu1", X$x1), lab("mu2", X$x2), lab("lnsig2_1", X$x3), lab("lnsig2_2", X$x4),
          if (estimate_rho) lab("rho", X$x5))
  V  <- solve(opt$hessian)
  se <- sqrt(diag(V))
  tab <- cbind(Estimate = opt$par, Std.Error = se, z = opt$par / se,
               p = 2 * pnorm(-abs(opt$par / se)))
  rownames(tab) <- nm

  list(coef = unname(opt$par), table = tab, logLik = -opt$value, vcov = V,
       start = start, convergence = opt$convergence,
       entropy = bvn_entropy(opt$par, y1, y2, X$x1, X$x2, X$x3, X$x4, X$x5,
                             estimate_rho))
}

## =====================================================================
## Contoh + self-test. Jalankan: Rscript 04_bivariate_normal_pdf.R
## =====================================================================
if (sys.nframe() == 0L) {
  set.seed(4)
  n <- 3000
  z <- rnorm(n); w <- runif(n)
  x1 <- cbind(const = 1, z = z); x2 <- cbind(const = 1, w = w)
  x3 <- cbind(const = 1, w = w); x4 <- NULL
  x5 <- cbind(const = 1, w = w)
  btrue <- c(1, 2,  -1, 0.5,  0, 1,  0.3,  0.4, 1.2)
  s1 <- exp(0 + 1 * w); s2 <- exp(0.3); r <- tanh((0.4 + 1.2 * w) / 2)
  e1 <- rnorm(n); e2 <- r * e1 + sqrt(1 - r^2) * rnorm(n)
  y1 <- 1 + 2 * z + sqrt(s1) * e1
  y2 <- -1 + 0.5 * w + sqrt(s2) * e2

  fit <- bvn_fit(y1, y2, x1, x2, x3, x4, x5)
  print(round(fit$table, 4))
  cat("logLik =", fit$logLik, "\n"); print(fit$entropy)

  ok <- function(label, cond) cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", label))
  ok("parameter sebenarnya dalam 3 SE",
     all(abs(fit$coef - btrue) < 3 * sqrt(diag(fit$vcov))))

  ## Cek densitas dengan faktorisasi f(y1,y2) = f(y1) f(y2|y1)
  b <- fit$coef
  L <- .bvn_links(b, .bvn_designs(n, x1, x2, x3, x4, x5), TRUE)
  ref <- dnorm(y1, L$mu1, sqrt(L$sigsq1), log = TRUE) +
         dnorm(y2, L$mu2 + L$corr * sqrt(L$sigsq2 / L$sigsq1) * (y1 - L$mu1),
               sqrt(L$sigsq2 * (1 - L$corr^2)), log = TRUE)
  ok("loglik == f(y1)*f(y2|y1)",
     isTRUE(all.equal(sum(bvn_loglik(b, y1, y2, x1, x2, x3, x4, x5)), sum(ref))))

  ## Regresor sama di kedua persamaan + varians/korelasi konstan
  ## -> beta ML = OLS per persamaan (hasil SUR), sigma2 = RSS/n
  f0 <- bvn_fit(y1, y2, x1, x1)
  r1 <- resid(lm(y1 ~ z)); r2 <- resid(lm(y2 ~ z))
  ok("beta == OLS per persamaan",
     isTRUE(all.equal(f0$coef[1:4], unname(c(coef(lm(y1 ~ z)), coef(lm(y2 ~ z)))),
                      tolerance = 1e-5)))
  ok("rho == korelasi residual",
     isTRUE(all.equal(tanh(f0$coef[7] / 2),
                      sum(r1 * r2) / sqrt(sum(r1^2) * sum(r2^2)), tolerance = 1e-5)))
  ## Model tanpa rho (corparm >= 1)
  f1 <- bvn_fit(y1, y2, x1, x2, x3, x4, estimate_rho = FALSE)
  ok("estimate_rho=FALSE == dua regresi normal terpisah (logLik)",
     isTRUE(all.equal(f1$logLik,
       sum(dnorm(y1, x1 %*% f1$coef[1:2], sqrt(exp(x3 %*% f1$coef[5:6])), log = TRUE)) +
       sum(dnorm(y2, x2 %*% f1$coef[3:4], sqrt(exp(f1$coef[7])), log = TRUE)))))
}

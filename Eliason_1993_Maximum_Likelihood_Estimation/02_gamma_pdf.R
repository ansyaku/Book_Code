## =====================================================================
## The Gamma PDF Model  (terjemahan R dari Appendix GAUSS, hlm. 71-74)
##
##   y_i ~ Gamma(mean = mu_i, shape = nu_i),  y_i > 0
##   mu_i = exp(x1_i' beta)     (link log)
##   nu_i = exp(x2_i' gamma)    (link log)
##   f(y) = (nu/mu)^nu * y^(nu-1) * exp(-nu*y/mu) / Gamma(nu)
##
## Isi:
##   gamma_strts()   = proc strts   (OLS pada ln(y), lalu nu dari momen)
##   gamma_loglik()  = proc loglik
##   gamma_entropy() = proc entropy
##   gamma_fit()     = pengganti modul MAXLIK GAUSS (pakai optim)
##
## Konvensi: x1 dan x2 matriks dengan kolom pertama = 1.
## x2 = NULL berarti nu konstan.
## =====================================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

.as_design <- function(x, n) {
  if (is.null(x)) return(matrix(1, n, 1, dimnames = list(NULL, "(Intercept)")))
  x <- as.matrix(x)
  if (nrow(x) != n) stop("Jumlah baris matriks desain tidak sama dengan length(y)")
  x
}

## ---- proc strts ------------------------------------------------------
## Catatan: di GAUSS 'sigsq' dipakai tanpa diinisialisasi
## (sigsq = sigsq + ...); di sini diartikan mulai dari 0.
gamma_strts <- function(y, x1, x2 = NULL) {
  y   <- as.vector(y)
  if (any(y <= 0)) stop("Model Gamma butuh y > 0")
  obs <- length(y)
  x1  <- .as_design(x1, obs)
  x2  <- .as_design(x2, obs)

  ly   <- log(y)
  bols <- solve(crossprod(x1), crossprod(x1, ly))   # OLS pada ln(y)
  mu   <- as.vector(exp(x1 %*% bols))
  sigsq <- sum(((y - mu) / mu)^2)                    # jumlah kuadrat CV
  nuc   <- obs / sigsq                               # nu = 1 / CV^2

  c(bols, log(nuc), rep(0, ncol(x2) - 1))
}

## ---- proc loglik -----------------------------------------------------
## lgamma(nu) dipakai sebagai pengganti ln(gamma(nu)) (identik, tapi
## tidak overflow untuk nu besar).
gamma_loglik <- function(b, y, x1, x2 = NULL) {
  y  <- as.vector(y)
  x1 <- .as_design(x1, length(y))
  x2 <- .as_design(x2, length(y))
  k1 <- ncol(x1)

  mu <- as.vector(exp(x1 %*% b[1:k1]))
  nu <- as.vector(exp(x2 %*% b[(k1 + 1):length(b)]))

  -lgamma(nu) + nu * log(nu) - nu * log(mu) + (nu - 1) * log(y) - (nu / mu) * y
}

## ---- proc entropy ----------------------------------------------------
## CATATAN KOREKSI: di GAUSS tertulis
##   nu0 = obs./((yy0./(ybar.^2)) - (2.*obs) + (obs.^2))
## Penyebutnya seharusnya sum((y-ybar)^2)/ybar^2 = yy0/ybar^2 - 2*obs + obs
##                                               = yy0/ybar^2 - obs.
## Suku "obs.^2" adalah salah ketik (untuk n=100 hasilnya nu0 ~ 0.01,
## jelas keliru). Di sini dipakai estimator momen yang benar:
##   nu0 = 1 / CV^2 = obs / (yy0/ybar^2 - obs)
gamma_entropy <- function(b, y, x1, x2 = NULL) {
  y   <- as.vector(y)
  obs <- length(y)
  x1  <- .as_design(x1, obs)
  x2  <- .as_design(x2, obs)
  k1  <- ncol(x1)

  yy0  <- sum(y^2)
  ybar <- mean(y)
  nu0  <- obs / (yy0 / ybar^2 - obs)
  lp0  <- -lgamma(nu0) + nu0 * log(nu0) - nu0 * log(ybar) +
          (nu0 - 1) * log(y) - (nu0 / ybar) * y
  sst  <- -sum(lp0)

  mu    <- as.vector(exp(x1 %*% b[1:k1]))
  nu    <- as.vector(exp(x2 %*% b[(k1 + 1):length(b)]))
  lphat <- -lgamma(nu) + nu * log(nu) - nu * log(mu) +
           (nu - 1) * log(y) - (nu / mu) * y

  ssm <- sum(lphat - lp0)
  sse <- -sum(lphat)
  c(sst = sst, sse = sse, ssm = ssm, rent = ssm / sst)
}

## ---- Estimasi ML -----------------------------------------------------
gamma_fit <- function(y, x1, x2 = NULL, start = NULL,
                      control = list()) {
  y  <- as.vector(y)
  x1 <- .as_design(x1, length(y))
  x2 <- .as_design(x2, length(y))
  if (is.null(start)) start <- gamma_strts(y, x1, x2)

  nll <- function(b) -sum(gamma_loglik(b, y, x1, x2))
  ctrl <- modifyList(list(maxit = 5000, reltol = 1e-12,
                          ndeps = rep(1e-5, length(start))), control)
  opt  <- optim(start, nll, method = "BFGS", hessian = TRUE, control = ctrl)
  if (opt$convergence != 0) warning("optim belum konvergen (kode ", opt$convergence, ")")

  nm <- c(paste0("lnmu:", colnames(x1) %||% paste0("x1_", seq_len(ncol(x1)))),
          paste0("lnnu:", colnames(x2) %||% paste0("x2_", seq_len(ncol(x2)))))
  V  <- solve(opt$hessian)
  se <- sqrt(diag(V))
  tab <- cbind(Estimate = opt$par, Std.Error = se, z = opt$par / se,
               p = 2 * pnorm(-abs(opt$par / se)))
  rownames(tab) <- nm

  list(coef = unname(opt$par), table = tab, logLik = -opt$value, vcov = V,
       start = start, convergence = opt$convergence,
       entropy = gamma_entropy(opt$par, y, x1, x2))
}

## =====================================================================
## Contoh + self-test. Jalankan: Rscript 02_gamma_pdf.R
## =====================================================================
if (sys.nframe() == 0L) {
  set.seed(2)
  n  <- 2000
  z  <- rnorm(n); w <- runif(n)
  x1 <- cbind(const = 1, z = z)
  x2 <- cbind(const = 1, w = w)
  mu <- exp(0.5 + 0.8 * z); nu <- exp(0.3 + 1.2 * w)
  y  <- rgamma(n, shape = nu, rate = nu / mu)

  fit <- gamma_fit(y, x1, x2)
  print(round(fit$table, 4))
  cat("logLik =", fit$logLik, "\n"); print(fit$entropy)

  ok <- function(label, cond) cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", label))
  b <- fit$coef
  ok("loglik == sum(dgamma(log=TRUE))",
     isTRUE(all.equal(sum(gamma_loglik(b, y, x1, x2)),
                      sum(dgamma(y, shape = exp(x2 %*% b[3:4]),
                                 rate = exp(x2 %*% b[3:4]) / exp(x1 %*% b[1:2]), log = TRUE)))))
  ok("parameter sebenarnya (0.5, 0.8, 0.3, 1.2) dalam 3 SE",
     all(abs(b - c(0.5, 0.8, 0.3, 1.2)) < 3 * sqrt(diag(fit$vcov))))
  f0 <- gamma_fit(y, x1, NULL)   # nu konstan -> beta sama dengan GLM Gamma(log)
  ok("beta == glm(Gamma(link='log')) kalau x2 hanya konstanta",
     isTRUE(all.equal(f0$coef[1:2], unname(coef(glm(y ~ z, family = Gamma(link = "log")))),
                      tolerance = 1e-5)))
}

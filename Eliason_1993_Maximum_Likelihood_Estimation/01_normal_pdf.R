## =====================================================================
## The Normal PDF Model  (terjemahan R dari Appendix GAUSS, hlm. 68-71)
##
##   y_i ~ Normal(mu_i, sigma2_i)
##   mu_i     = x1_i' beta            (link identitas)
##   sigma2_i = exp(x2_i' gamma)      (link log)
##
## Isi:
##   normal_strts()   = proc strts    (nilai awal dari OLS)
##   normal_loglik()  = proc loglik   (log-likelihood per observasi)
##   normal_entropy() = proc entropy  (ukuran berbasis entropi)
##   normal_fit()     = pengganti modul MAXLIK GAUSS (pakai optim)
##
## Konvensi: x1 dan x2 adalah matriks dengan kolom pertama = 1 (konstanta).
## Kalau x2 = NULL, dipakai konstanta saja (varians homogen).
## Variabel global GAUSS (y, x1, x2, cx1, obs) dijadikan argumen fungsi.
## =====================================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

.as_design <- function(x, n) {
  if (is.null(x)) return(matrix(1, n, 1, dimnames = list(NULL, "(Intercept)")))
  x <- as.matrix(x)
  if (nrow(x) != n) stop("Jumlah baris matriks desain tidak sama dengan length(y)")
  x
}

## ---- proc strts ------------------------------------------------------
normal_strts <- function(y, x1, x2 = NULL) {
  y   <- as.vector(y)
  obs <- length(y)
  x1  <- .as_design(x1, obs)
  x2  <- .as_design(x2, obs)

  xx <- crossprod(x1)          # moment(x1,1) = x1'x1
  xy <- crossprod(x1, y)       # x1'y
  yy <- sum(y^2)               # moment(y,1)  = y'y

  bols   <- solve(xx, xy)                  # solpd(xy,xx)
  sigsqo <- (yy - sum(xy * bols)) / obs    # (yy - xy'bols)/obs

  c(bols, log(sigsqo), rep(0, ncol(x2) - 1))
}

## ---- proc loglik -----------------------------------------------------
## Mengembalikan vektor log-likelihood per observasi (seperti GAUSS).
normal_loglik <- function(b, y, x1, x2 = NULL) {
  y  <- as.vector(y)
  x1 <- .as_design(x1, length(y))
  x2 <- .as_design(x2, length(y))
  k1 <- ncol(x1)

  mu    <- as.vector(x1 %*% b[1:k1])
  sigsq <- as.vector(exp(x2 %*% b[(k1 + 1):length(b)]))

  -0.5 * (log(2 * pi * sigsq) + (y - mu)^2 / sigsq)
}

## ---- proc entropy ----------------------------------------------------
## b = estimasi FINAL.
## CATATAN KOREKSI: di GAUSS tertulis
##   ybar = meanc(y); yvar = (moment(y,1) - (ybar.^2)./obs)./obs
## Karena ybar di situ adalah RATA-RATA (bukan jumlah), rumus itu salah.
## Yang dimaksud (lihat versi bivariat, yang memakai sumc) adalah varians
## ML: yvar = (y'y - obs*ybar^2)/obs. Versi yang benar dipakai di sini.
## Densitas dihitung dalam skala log (ln(phat/p0) = lphat - lp0) supaya
## tidak underflow; secara matematis identik.
normal_entropy <- function(b, y, x1, x2 = NULL) {
  y   <- as.vector(y)
  obs <- length(y)
  x1  <- .as_design(x1, obs)
  x2  <- .as_design(x2, obs)
  k1  <- ncol(x1)

  ybar <- mean(y)
  yvar <- (sum(y^2) - obs * ybar^2) / obs
  lp0  <- -0.5 * log(2 * pi * yvar) - 0.5 * (y - ybar)^2 / yvar
  sst  <- -sum(lp0)

  mu    <- as.vector(x1 %*% b[1:k1])
  sigsq <- as.vector(exp(x2 %*% b[(k1 + 1):length(b)]))
  lphat <- -0.5 * log(2 * pi * sigsq) - 0.5 * (y - mu)^2 / sigsq

  ssm <- sum(lphat - lp0)
  sse <- -sum(lphat)
  c(sst = sst, sse = sse, ssm = ssm, rent = ssm / sst)
}

## ---- Estimasi ML (pengganti MAXLIK GAUSS) ----------------------------
normal_fit <- function(y, x1, x2 = NULL, start = NULL,
                       control = list()) {
  y  <- as.vector(y)
  x1 <- .as_design(x1, length(y))
  x2 <- .as_design(x2, length(y))
  if (is.null(start)) start <- normal_strts(y, x1, x2)

  nll <- function(b) -sum(normal_loglik(b, y, x1, x2))
  ctrl <- modifyList(list(maxit = 5000, reltol = 1e-12,
                          ndeps = rep(1e-5, length(start))), control)
  opt  <- optim(start, nll, method = "BFGS", hessian = TRUE, control = ctrl)
  if (opt$convergence != 0) warning("optim belum konvergen (kode ", opt$convergence, ")")

  nm <- c(paste0("mu:",    colnames(x1) %||% paste0("x1_", seq_len(ncol(x1)))),
          paste0("lnsig2:", colnames(x2) %||% paste0("x2_", seq_len(ncol(x2)))))
  se <- sqrt(diag(solve(opt$hessian)))
  tab <- cbind(Estimate = opt$par, Std.Error = se, z = opt$par / se,
               p = 2 * pnorm(-abs(opt$par / se)))
  rownames(tab) <- nm

  list(coef = unname(opt$par), table = tab, logLik = -opt$value, vcov = solve(opt$hessian),
       start = start, convergence = opt$convergence,
       entropy = normal_entropy(opt$par, y, x1, x2))
}

## =====================================================================
## Contoh + self-test. Jalankan: Rscript 01_normal_pdf.R
## (bagian ini tidak ikut jalan kalau file di-source())
## =====================================================================
if (sys.nframe() == 0L) {
  set.seed(1)
  n  <- 2000
  z  <- rnorm(n); w <- runif(n)
  x1 <- cbind(const = 1, z = z)
  x2 <- cbind(const = 1, w = w)
  y  <- 1 + 2 * z + rnorm(n, sd = sqrt(exp(-0.5 + 1.5 * w)))

  fit <- normal_fit(y, x1, x2)
  print(round(fit$table, 4))
  cat("logLik =", fit$logLik, "\n"); print(fit$entropy)

  ok <- function(label, cond) cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", label))
  b <- fit$coef
  ok("loglik == sum(dnorm(log=TRUE))",
     isTRUE(all.equal(sum(normal_loglik(b, y, x1, x2)),
                      sum(dnorm(y, x1 %*% b[1:2], sqrt(exp(x2 %*% b[3:4])), log = TRUE)))))
  ok("parameter sebenarnya (1, 2, -0.5, 1.5) dalam 3 SE",
     all(abs(b - c(1, 2, -0.5, 1.5)) < 3 * sqrt(diag(fit$vcov))))
  f0 <- normal_fit(y, x1, NULL)   # varians homogen -> harus sama dengan OLS
  ok("beta == lm() kalau x2 hanya konstanta",
     isTRUE(all.equal(f0$coef[1:2], unname(coef(lm(y ~ z))), tolerance = 1e-5)))
  ok("sigma2 == RSS/n kalau x2 hanya konstanta",
     isTRUE(all.equal(exp(f0$coef[3]), sum(resid(lm(y ~ z))^2) / n, tolerance = 1e-5)))
  ok("rent di antara 0 dan 1", fit$entropy["rent"] > 0 && fit$entropy["rent"] < 1)
}

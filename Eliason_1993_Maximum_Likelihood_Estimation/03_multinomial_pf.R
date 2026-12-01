## =====================================================================
## The Multinomial PF Model  (terjemahan R dari Appendix GAUSS, hlm. 75-77)
##
##   yvec_i ∈ {1, ..., J}, kategori J = kategori acuan (reference)
##   P(y=j) = exp(x_i' b_j) / (1 + sum_{k<J} exp(x_i' b_k)),  j = 1..J-1
##   P(y=J) = 1 / (1 + sum_{k<J} exp(x_i' b_k))
##
## Urutan parameter b (sama dengan GAUSS: svs = vec(bm), bm = kh x h):
##   koefisien kategori 1 (kh buah), lalu kategori 2, ..., kategori J-1.
##
## Isi:
##   mnl_strts()   = proc strts
##   mnl_loglik()  = proc loglik
##   mnl_entropy() = proc entropy
##   mnl_fit()     = pengganti modul MAXLIK GAUSS (pakai optim)
##
## Konvensi: x matriks dengan kolom pertama = 1. yvec bilangan bulat 1..J
## (faktor juga boleh; urutan level = urutan kategori, level terakhir = acuan).
## =====================================================================

.mnl_y <- function(yvec) {
  if (is.factor(yvec)) yvec <- as.integer(yvec)
  yvec <- as.integer(yvec)
  J <- max(yvec)
  if (!all(yvec %in% seq_len(J)) || any(tabulate(yvec, J) == 0))
    stop("yvec harus berisi bilangan bulat 1..J dan setiap kategori harus muncul")
  list(yvec = yvec, J = J, h = J - 1L,
       Y = 1 * outer(yvec, seq_len(J - 1L), "=="))   # yvec .== seqa(1,1,h)'
}

## ---- proc strts ------------------------------------------------------
## Nilai awal dari OLS (linear probability model) yang dilinearisasi di
## sekitar log-odds marginal.
## CATATAN KOREKSI: di GAUSS tertulis  dl = pmarg - vc*dv  dengan pmarg
## dan dv vektor BARIS (1 x h) -> tidak konformabel untuk h > 1.
## Maksudnya dl = pmarg' - vc*dv' (vektor kolom h x 1); itu yang dipakai.
## (Juga 'h = maxc(y)-1' di GAUSS dipakai sebelum y didefinisikan;
##  maksudnya maxc(yvec)-1.)
mnl_strts <- function(yvec, x) {
  yy  <- .mnl_y(yvec)
  Y   <- yy$Y; h <- yy$h
  x   <- as.matrix(x)
  kh  <- ncol(x)
  obs <- nrow(Y)

  xx     <- crossprod(x)                    # moment(x,1)
  xy     <- crossprod(x, Y)                 # x'y   (kh x h)
  pmarg  <- colSums(Y) / obs                # proporsi marginal kategori 1..h
  pmargl <- 1 - sum(pmarg)                  # proporsi kategori acuan J
  dv     <- log(pmarg / pmargl)             # log-odds marginal vs kategori J
  vc     <- diag(pmarg, h) - tcrossprod(pmarg)   # (eye(h)-pmarg).*pmarg'
  invvc  <- solve(vc)

  dl   <- pmarg - as.vector(vc %*% dv)
  bmls <- solve(xx, xy)                     # invpd(xx)*xy
  vv   <- matrix(0, kh, h)
  vv[1, ] <- dl
  bm   <- (bmls - vv) %*% invvc
  as.vector(bm)                             # vec(bm)
}

## ---- proc loglik -----------------------------------------------------
## Dihitung dengan log-sum-exp (identik secara matematis dengan
## ln(p) .* y di GAUSS, tapi tidak menghasilkan -Inf*0 = NaN).
mnl_loglik <- function(b, yvec, x) {
  yy <- .mnl_y(yvec)
  x  <- as.matrix(x)
  kh <- ncol(x)
  bm <- matrix(b, kh, yy$h)                 # reshape(b,h,kh)'

  eta <- cbind(x %*% bm, 0)                 # kategori J: eta = 0
  m   <- apply(eta, 1, max)
  lse <- m + log(rowSums(exp(eta - m)))
  lp  <- eta - lse                          # ln P(y=j), n x J
  Yf  <- cbind(yy$Y, 1 - rowSums(yy$Y))     # y ~ (1 - sumc(y'))
  rowSums(Yf * lp)
}

mnl_prob <- function(b, x) {
  x  <- as.matrix(x)
  bm <- matrix(b, ncol(x))
  p  <- exp(x %*% bm)
  p  <- p / (1 + rowSums(p))
  cbind(p, 1 - rowSums(p))
}

## ---- proc entropy ----------------------------------------------------
## sst = obs * entropi distribusi marginal
## sse = jumlah entropi probabilitas prediksi tiap observasi
## (di GAUSS ada salah ketik 'sseei' vs 'ssei' di dalam loop; di sini
##  akumulatornya satu variabel.)
mnl_entropy <- function(b, yvec, x) {
  yy  <- .mnl_y(yvec)
  obs <- length(yy$yvec)
  pm  <- tabulate(yy$yvec, yy$J) / obs                # termasuk kategori J
  sst <- obs * (-sum(pm * log(pm)))

  P   <- mnl_prob(b, x)
  plp <- ifelse(P > 0, P * log(P), 0)                 # 0*ln(0) = 0
  sse <- -sum(plp)
  ssm <- sst - sse
  c(sst = sst, sse = sse, ssm = ssm, rent = ssm / sst)
}

## ---- Estimasi ML -----------------------------------------------------
mnl_fit <- function(yvec, x, start = NULL,
                    control = list()) {
  yy <- .mnl_y(yvec)
  x  <- as.matrix(x)
  if (is.null(start)) start <- mnl_strts(yy$yvec, x)

  nll <- function(b) -sum(mnl_loglik(b, yy$yvec, x))
  ctrl <- modifyList(list(maxit = 5000, reltol = 1e-12,
                          ndeps = rep(1e-5, length(start))), control)
  opt  <- optim(start, nll, method = "BFGS", hessian = TRUE, control = ctrl)
  if (opt$convergence != 0) warning("optim belum konvergen (kode ", opt$convergence, ")")

  xn <- colnames(x); if (is.null(xn)) xn <- paste0("x", seq_len(ncol(x)))
  nm <- as.vector(outer(xn, seq_len(yy$h), function(a, j) paste0("cat", j, ":", a)))
  V  <- solve(opt$hessian)
  se <- sqrt(diag(V))
  tab <- cbind(Estimate = opt$par, Std.Error = se, z = opt$par / se,
               p = 2 * pnorm(-abs(opt$par / se)))
  rownames(tab) <- nm

  list(coef = unname(opt$par), table = tab, logLik = -opt$value, vcov = V,
       start = start, convergence = opt$convergence,
       entropy = mnl_entropy(opt$par, yy$yvec, x))
}

## =====================================================================
## Contoh + self-test. Jalankan: Rscript 03_multinomial_pf.R
## =====================================================================
if (sys.nframe() == 0L) {
  set.seed(3)
  n  <- 3000
  z  <- rnorm(n); w <- rbinom(n, 1, 0.4)
  x  <- cbind(const = 1, z = z, w = w)
  Btrue <- cbind(c(0.5, 1.0, -0.5),        # kategori 1 vs 3
                 c(-0.3, -0.8, 1.0))       # kategori 2 vs 3
  P <- mnl_prob(as.vector(Btrue), x)
  yvec <- apply(P, 1, function(p) sample(1:3, 1, prob = p))

  fit <- mnl_fit(yvec, x)
  print(round(fit$table, 4))
  cat("logLik =", fit$logLik, "\n"); print(fit$entropy)

  ok <- function(label, cond) cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", label))
  b <- fit$coef
  ok("loglik == sum(log P[y])",
     isTRUE(all.equal(sum(mnl_loglik(b, yvec, x)),
                      sum(log(mnl_prob(b, x)[cbind(1:n, yvec)])))))
  ok("parameter sebenarnya dalam 3 SE",
     all(abs(b - as.vector(Btrue)) < 3 * sqrt(diag(fit$vcov))))
  ## J = 2 -> harus sama dengan logit biner glm()
  yb <- ifelse(yvec == 1, 1L, 2L)
  fb <- mnl_fit(yb, x)
  ok("J=2 sama dengan glm(binomial)",
     isTRUE(all.equal(fb$coef, unname(coef(glm(I(yb == 1) ~ z + w, family = binomial))),
                      tolerance = 1e-5)))
  if (requireNamespace("nnet", quietly = TRUE)) {
    m <- nnet::multinom(factor(yvec, levels = c(3, 1, 2)) ~ z + w, trace = FALSE,
                        reltol = 1e-12, maxit = 1000)
    ok("J=3 sama dengan nnet::multinom",
       isTRUE(all.equal(b, as.vector(t(coef(m))), tolerance = 1e-4)))
  }
}

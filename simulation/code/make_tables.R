# LaTeX table bodies for Section 4 and Supplement E from the rerun results.
# Usage: Rscript make_tables.R <results dir (c = 0.01)> <results dir (c = 0.1)> <output dir>
# If <results dir (c = 0.01)> holds vector_slope.csv and vector_pairs.csv (vector.R / vector_tables.R),
# the main-text tables get three Vector columns, filled in the Unweighted and PVE*=0.95 rows
# (the vector method has no truncation) and "---" in the PVE*=0.99 rows.
a <- commandArgs(TRUE); res <- a[1]; res01 <- a[2]; out <- a[3]; dir.create(out, showWarnings = FALSE)
vs <- if (file.exists(file.path(res, "vector_slope.csv"))) read.csv(file.path(res, "vector_slope.csv"))
vp <- if (file.exists(file.path(res, "vector_pairs.csv"))) read.csv(file.path(res, "vector_pairs.csv"))
f4 <- function(x) formatC(x, format = "f", digits = 4)
f4s <- function(x) if (is.character(x)) x else f4(x)
ise <- read.csv(file.path(res, "ise_tables.csv"))
ise$m <- c("Unweighted-QR" = "u", "Np-QR" = "np", "Para-QR" = "para")[ise$Method]
pr <- read.csv(file.path(res, "pairs_table.csv"))
pr$pve_star <- as.numeric(sub("PVE\\*=([0-9.]+),.*", "\\1", pr$combo)); pr$pve <- as.numeric(sub(".*PVE=([0-9.]+)", "\\1", pr$combo))
taus <- c(0.25, 0.5, 0.75); tlab <- c("0.25", "0.50", "0.75")

# one block of rows: tau x {Unweighted, PVE*=.95 Np/Para, PVE*=.99 Np/Para}; cols = 3 stats at PVE .95 then .99
block <- function(get, stats, title, vget = NULL) {
  s <- c(sprintf("\t& \\multicolumn{%d}{l}{\\textbf{%s}} \\\\", if (is.null(vget)) 8 else 11, title))
  for (j in 1:3) {
    v <- function(meth, ps) {
      x <- unlist(lapply(c(0.95, 0.99), function(p) get(taus[j], meth, ps, p)[stats]))
      if (is.null(vget)) x else c(f4(x), if (ps == 0.95) f4(vget(taus[j], meth)) else rep("---", 3))
    }
    s <- c(s, sprintf("\t%s & \\multicolumn{2}{l}{Unweighted} & %s \\\\", tlab[j], paste(f4s(v("u", 0.95)), collapse = " & ")),
      sprintf("\t& PVE$^*=0.95$ & Np & %s \\\\", paste(f4s(v("np", 0.95)), collapse = " & ")),
      sprintf("\t& & Para & %s \\\\", paste(f4s(v("para", 0.95)), collapse = " & ")),
      sprintf("\t& PVE$^*=0.99$ & Np & %s \\\\", paste(f4s(v("np", 0.99)), collapse = " & ")),
      sprintf("\t& & Para & %s \\\\", paste(f4s(v("para", 0.99)), collapse = " & ")),
      if (j < 3) "\t\\addlinespace[0.5ex]" else NULL)
  }
  s
}
get_ise <- function(setting, het, N) function(tau, meth, ps, p) {
  combo <- if (ps == 0.95) (if (p == 0.95) 1 else 2) else (if (p == 0.95) 3 else 4)
  r <- ise[ise$setting == setting & ise$het == het & ise$N == N & abs(ise$tau - tau) < 1e-9 & ise$combo == combo & ise$m == meth, ]
  stopifnot(nrow(r) == 1); unlist(r[c("MISE", "AISE", "ISB")])
}
get_pair <- function(pair, het, N) function(tau, meth, ps, p) {
  if (meth == "u") ps <- 0.95
  r <- pr[pr$pair == pair & pr$het == het & pr$N == N & abs(pr$tau - tau) < 1e-9 & pr$pve_star == ps & pr$pve == p & pr$method == meth, ]
  stopifnot(nrow(r) == 1); c(Bias = r$bias, Variance = r$var, RMSE = r$rmse)
}
get_vec <- function(setting, het, N) if (!is.null(vs)) function(tau, meth) {
  r <- vs[vs$setting == setting & vs$het == het & vs$N == N & abs(vs$tau - tau) < 1e-9 & vs$method == meth, ]
  stopifnot(nrow(r) == 1); unlist(r[c("MedSE", "MSE", "SB")])
}
get_vpair <- function(pair, het, N) if (!is.null(vp)) function(tau, meth) {
  r <- vp[vp$pair == pair & vp$het == het & vp$N == N & abs(vp$tau - tau) < 1e-9 & vp$method == meth, ]
  stopifnot(nrow(r) == 1); c(r$bias, r$var, r$rmse)
}
err <- function(het) if (het) "heteroscedastic" else "homoscedastic"
w <- function(lines, file) writeLines(lines, file.path(out, file))

# main text: Setting 1 homoscedastic; Pair 1 homoscedastic
w(c(block(get_ise("simu1", FALSE, 400), 1:3, "homoscedastic $N=400$", get_vec("simu1", FALSE, 400)), "\t\\addlinespace[1.5ex]",
    block(get_ise("simu1", FALSE, 800), 1:3, "homoscedastic $N=800$", get_vec("simu1", FALSE, 800))), "main_setting1.tex")
w(c(block(get_pair("pair1", FALSE, 400), 1:3, "homoscedastic $N=400$", get_vpair("pair1", FALSE, 400)), "\t\\addlinespace[1.5ex]",
    block(get_pair("pair1", FALSE, 800), 1:3, "homoscedastic $N=800$", get_vpair("pair1", FALSE, 800))), "main_pair1.tex")
# supplement: settings in pairs (1-2, 3-4, 5-6), each error type; pairs (1-2, 3-4), each error type
for (het in c(FALSE, TRUE)) {
  for (k in c(1, 3, 5)) {
    L <- NULL
    for (s in k:(k + 1)) for (N in c(400, 800))
      L <- c(L, block(get_ise(paste0("simu", s), het, N), 1:3, sprintf("%s $N=%d$, Setting %d", err(het), N, s)), "\t\\addlinespace[1.5ex]")
    w(head(L, -1), sprintf("supp_settings%d%d_%s.tex", k, k + 1, if (het) "het" else "homo"))
  }
  for (k in c(1, 3)) {
    L <- NULL
    for (p in k:(k + 1)) for (N in c(400, 800))
      L <- c(L, block(get_pair(paste0("pair", p), het, N), 1:3, sprintf("%s $N=%d$, Pair %d", err(het), N, p)), "\t\\addlinespace[1.5ex]")
    w(head(L, -1), sprintf("supp_pairs%d%d_%s.tex", k, k + 1, if (het) "het" else "homo"))
  }
}

# coverage (95%): main = Pair 1, parametric normal and nonparametric percentile; supplement = all pairs, all four
cv <- read.csv(file.path(res, "coverage_levels.csv")); cv <- cv[abs(cv$level - 0.95) < 1e-9, ]
g <- function(pair, N, tau, meth) cv[cv$pair == pair & cv$N == N & abs(cv$tau - tau) < 1e-9 & cv$method == meth, ]
L <- NULL
for (N in c(400, 800)) { for (j in 1:3) {
  p <- g("pair1", N, taus[j], "para"); n <- g("pair1", N, taus[j], "np")
  L <- c(L, sprintf("\t%s & %s & %.1f & %.2f & %.1f & %.2f & %.1f & %.2f \\\\", if (j == 1) N else "", tlab[j],
    p$normal, p$len_normal, p$percentile, p$len_percentile, n$percentile, n$len_percentile)) }
  if (N == 400) L <- c(L, "\t\\addlinespace") }
w(L, "main_coverage.tex")
L <- NULL
for (pair in paste0("pair", 1:4)) { L <- c(L, sprintf("\t\\multicolumn{10}{l}{\\textbf{Pair %s}} \\\\", sub("pair", "", pair)))
  for (N in c(400, 800)) for (j in 1:3) {
    p <- g(pair, N, taus[j], "para"); n <- g(pair, N, taus[j], "np")
    L <- c(L, sprintf("\t%s & %s & %.1f & %.2f & %.1f & %.2f & %.1f & %.2f & %.1f & %.2f \\\\", if (j == 1) N else "", tlab[j],
      p$normal, p$len_normal, p$percentile, p$len_percentile, n$normal, n$len_normal, n$percentile, n$len_percentile)) }
  if (pair != "pair4") L <- c(L, "\t\\addlinespace") }
w(L, "supp_coverage.tex")

# sensitivity to c: nonparametric weights, slope (median over configurations), Pair 3 coverage
ws <- function(d) { x <- read.csv(file.path(d, "weights_summary.csv")); x[x$method == "Nonparametric" & x$pve_star == 0.95, ] }
w1 <- ws(res); w0 <- ws(res01)
is0 <- read.csv(file.path(res01, "ise_tables.csv")); cv0 <- read.csv(file.path(res01, "coverage_levels.csv"))
L <- NULL
for (s in 1:6) for (N in c(400, 800)) {
  tag <- paste0("simu", c("1", "23", "23", "45", "45", "6")[s], "_N", N)
  r <- function(wd, isd) { ww <- wd[wd$tag == tag, ]; ii <- isd[isd$setting == paste0("simu", s) & isd$N == N & isd$Method == "Np-QR", ]
    c(median(ww$theta), median(ww$ess), median(ww$max_wcor), median(ii$AISE), median(ii$ISB)) }
  v0 <- r(w0, is0); v1 <- r(w1, ise)
  L <- c(L, sprintf("\t%s & %d & %.3f & %.3f & %.0f & %.0f & %.3f & %.3f & %.4f & %.4f & %.4f & %.4f \\\\",
    if (N == 400) s else "", N, v0[1], v1[1], v0[2], v1[2], v0[3], v1[3], v0[4], v1[4], v0[5], v1[5]))
}
w(L, "supp_sensitivity_c.tex")
cat("tables written to", out, "\n"); print(list.files(out))

# vector method, all settings (supplement): MSE and SB at each tau; rows setting x N x method; one file per error type
if (!is.null(vs)) {
  ml <- c(u = "Unweighted", np = "Np", para = "Para")
  for (het in c(FALSE, TRUE)) {
    L <- NULL
    for (s in 1:6) for (N in c(400, 800)) for (m in names(ml)) {
      v <- sapply(taus, function(tau) { r <- vs[vs$setting == paste0("simu", s) & vs$het == het & vs$N == N & abs(vs$tau - tau) < 1e-9 & vs$method == m, ]
        stopifnot(nrow(r) == 1); c(r$MSE, r$SB) })
      L <- c(L, sprintf("\t%s & %s & %s & %s \\\\", if (N == 400 && m == "u") s else "", if (m == "u") N else "", ml[m], paste(f4(v), collapse = " & ")))
      if (m == "para" && !(s == 6 && N == 800)) L <- c(L, if (N == 800) "\t\\addlinespace[1ex]" else "\t\\addlinespace[0.3ex]")
    }
    w(L, sprintf("supp_vector_%s.tex", if (het) "het" else "homo"))
  }
}

# Numbers quoted in the Section 4 text (c = 0.01 results).
# Usage: Rscript text_numbers.R <results dir, e.g. results/c0.01>
r <- commandArgs(TRUE)[1]; s <- read.csv(file.path(r, "ise_tables.csv")); s$m <- c("Unweighted-QR"="u","Np-QR"="np","Para-QR"="para")[s$Method]
w <- reshape(s[, c("setting","N","tau","combo","het","m","MISE","AISE","ISB")], idvar = c("setting","N","tau","combo","het"), timevar = "m", direction = "wide")
w$pve <- ifelse(w$combo %% 2 == 1, 0.95, 0.99); w$ps <- ifelse(w$combo <= 2, 0.95, 0.99)
cat("ISB reduced vs unweighted: np", sum(w$ISB.np < w$ISB.u), "para", sum(w$ISB.para < w$ISB.u), "of", nrow(w), "\n")
for (p in c(.95,.99)) for (ps in c(.95,.99)) { x <- w[w$pve==p & w$ps==ps,]
  cat(sprintf("PVE=%.2f PVE*=%.2f: AISE > unweighted: np %d, para %d of %d; MISE>u np %d para %d\n", p, ps, sum(x$AISE.np > x$AISE.u), sum(x$AISE.para > x$AISE.u), nrow(x), sum(x$MISE.np>x$MISE.u), sum(x$MISE.para>x$MISE.u))) }
cat("\nNp beats Para by setting (AISE / MISE / ISB), of 48:\n")
print(aggregate(cbind(AISE = AISE.np < AISE.para, MISE = MISE.np < MISE.para, ISB = ISB.np < ISB.para) ~ setting, w, sum))
cat("\nBy PVE (Settings 1-5): np AISE < para\n"); print(aggregate(cbind(n = AISE.np < AISE.para) ~ pve, w[w$setting != "simu6",], sum))
cat("\nISB N=800 < N=400 (same config), by method and setting:\n")
k <- merge(w[w$N==400,], w[w$N==800,], by = c("setting","tau","combo","het"))
print(aggregate(cbind(np = ISB.np.y < ISB.np.x, para = ISB.para.y < ISB.para.x, aise_np = AISE.np.y < AISE.np.x, aise_para = AISE.para.y < AISE.para.x) ~ setting, k, sum))
cat("\nSetting 1 homo N=400 tau=.25:\n"); print(subset(w, setting=="simu1" & !het & N==400 & tau==.25)[, c("combo","AISE.u","AISE.np","AISE.para")])
cat("\nSetting 6 vs Settings 1 medians (para, np AISE):\n"); print(aggregate(cbind(AISE.para, AISE.np, ISB.para, ISB.np) ~ setting, w, median), digits=3)
cat("\nSetting 6 PVE* effect (para AISE, PVE*=.99 vs .95, same PVE):\n")
z <- merge(w[w$setting=="simu6" & w$ps==.95,], w[w$setting=="simu6" & w$ps==.99,], by=c("setting","N","tau","het","pve"))
cat("para improves:", sum(z$AISE.para.y < z$AISE.para.x), "of", nrow(z), "; np improves:", sum(z$AISE.np.y < z$AISE.np.x), "\n")
cat("\nTail vs median (median over configs of AISE by tau, para/np/u):\n"); print(aggregate(cbind(AISE.u, AISE.np, AISE.para) ~ tau, w, median), digits=3)
p <- read.csv(file.path(r, "pairs_table.csv"))
cat("\nPair 1 homo tau=.5:\n"); print(subset(p, pair=="pair1" & !het & tau==.5 & combo %in% c("PVE*=0.95, PVE=0.95","PVE*=0.95, PVE=0.99"))[, c("N","combo","method","bias","var","rmse")], digits=4, row.names=FALSE)
cat("\nPairs np vs para RMSE (homo+het), of configs:\n"); x <- reshape(p[p$method!="u", c("N","tau","combo","het","pair","method","rmse","bias")], idvar=c("N","tau","combo","het","pair"), timevar="method", direction="wide")
print(aggregate(cbind(np_better = rmse.np < rmse.para) ~ pair, x, function(v) paste0(sum(v), "/", length(v))))
cat("\nPairs |bias| N=800 < N=400 (np, para):\n"); kk <- merge(x[x$N==400,], x[x$N==800,], by=c("tau","combo","het","pair"))
print(aggregate(cbind(np = abs(bias.np.y) < abs(bias.np.x), para = abs(bias.para.y) < abs(bias.para.x)) ~ pair, kk, sum))
cv <- read.csv(file.path(r, "coverage_levels.csv")); cv <- cv[cv$level==.95,]
cat("\n95% coverage ranges over tau by pair, N:\n")
print(aggregate(cbind(para_normal = normal, np_percentile = percentile) ~ pair + N, merge(cv[cv$method=="para", c("pair","N","tau","normal")], cv[cv$method=="np", c("pair","N","tau","percentile")]), function(v) sprintf("%.1f-%.1f", min(v), max(v))))
print(aggregate(cbind(para_percentile = percentile) ~ pair + N, cv[cv$method=="para",], function(v) sprintf("%.1f-%.1f", min(v), max(v))))
print(aggregate(cbind(np_normal = normal) ~ pair + N, cv[cv$method=="np",], function(v) sprintf("%.1f-%.1f", min(v), max(v))))

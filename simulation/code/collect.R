# Collect the ISE tables written by revise_*.R into one CSV; print key comparisons.
# Usage: Rscript collect.R <out dir>
suppressMessages(library(openxlsx))
out <- commandArgs(TRUE)[1]
fs <- Sys.glob(file.path(out, "revise_*_N*", "simu*_N*_*.xlsx"))
rows <- lapply(fs, function(f) {
  m <- regmatches(basename(f), regexec("(simu[1-6])_N([0-9]+)_([0-9.]+)_([1-4])(_Hetero)?\\.xlsx", basename(f)))[[1]]
  d <- read.xlsx(f)
  data.frame(setting = m[2], N = as.integer(m[3]), tau = as.numeric(m[4]), combo = as.integer(m[5]),
             het = m[6] != "", d, check.names = FALSE)
})
tab <- do.call(rbind, rows)
tab$PVE_star <- ifelse(tab$combo <= 2, 0.95, 0.99); tab$PVE <- ifelse(tab$combo %% 2 == 1, 0.95, 0.99)
tab <- tab[order(tab$setting, tab$het, tab$N, tab$tau, tab$combo), ]
write.csv(tab, file.path(out, "ise_tables.csv"), row.names = FALSE)
cat("Setting 1, homoscedastic, N = 400, tau = 0.25\n")
print(subset(tab, setting == "simu1" & !het & N == 400 & tau == 0.25)[, c("combo", "PVE_star", "PVE", "Method", "MISE", "AISE", "ISB")], row.names = FALSE, digits = 4)

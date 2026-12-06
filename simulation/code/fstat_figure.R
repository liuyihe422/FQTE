# Boxplots of F-statistics from regressing each weight-model FPC score on the covariates
# (OLS vs parametric and nonparametric WLS), N = 400, Settings 1 and 2-3.
# Settings 2 and 3 share covariates, scores and weights, so they give identical F-statistics.
# Usage: Rscript fstat_figure.R <balance_long.csv> <out dir>
suppressMessages(library(ggplot2))
a <- commandArgs(TRUE); d <- read.csv(a[1]); out <- a[2]
d <- d[d$tag %in% c("simu1_N400", "simu23_N400"), ]
d$setting <- factor(ifelse(d$tag == "simu1_N400", "Setting 1", "Settings 2 and 3"))
d$method <- factor(c(OLS = "Unweighted", Parametric = "Para", Nonparametric = "Np")[d$method], levels = c("Unweighted", "Para", "Np"))
ord <- c("First", "Second", "Third", "Fourth", "Fifth", "Sixth")
for (ps in c(0.95, 0.99)) {
  x <- d[abs(d$pve_star - ps) < 1e-9, ]
  x$fpc <- factor(paste(ord[x$score], "FPC"), levels = paste(ord, "FPC"))
  # keep the scores retained in most replicates (L can vary by replicate)
  keep <- names(which(table(x$fpc[x$method == "Unweighted"]) >= 0.5 * max(table(x$fpc[x$method == "Unweighted"]))))
  x <- x[x$fpc %in% keep, ]; x$fpc <- droplevels(x$fpc)
  p <- ggplot(x, aes(method, pmax(F, 1e-4))) + geom_boxplot(outlier.size = 0.6, fill = "grey90") +
    facet_grid(setting ~ fpc) + scale_y_log10() +
    labs(x = NULL, y = "F statistic (log scale)") + theme_bw(base_size = 11) +
    theme(strip.background = element_rect(fill = "white"), axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(out, sprintf("F_Statistics_PVE%s_N400.png", ps)), p,
         width = 2.1 * nlevels(x$fpc) + 1, height = 5.2, dpi = 300)
  cat("PVE*", ps, ": panels", paste(levels(x$fpc), collapse = ", "), "\n")
  print(aggregate(F ~ method + fpc + setting, x, median), digits = 3)
}

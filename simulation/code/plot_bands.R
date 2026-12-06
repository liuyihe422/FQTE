# Draw the slope bootstrap band figures from bands_N<N>.rds (written by slope_bands.R on RIS).
# Usage: Rscript plot_bands.R <dir with rds> <out dir>
a <- commandArgs(TRUE)
for (f in Sys.glob(file.path(a[1], "bands_N*.rds"))) {
  r <- readRDS(f); al <- (1 - r$level) / 2; bt <- r$boot
  for (j in 1:3) {
    png(file.path(a[2], sprintf("%sbootstrap%d.png", c("0.25", "0.5", "0.75")[j], r$N)), width = 3000, height = 1800, res = 300)
    par(mar = c(4.5, 4.5, 1, 1))
    bp <- apply(bt[, j, "para", ], 1, quantile, c(al, 1 - al)); bn <- apply(bt[, j, "np", ], 1, quantile, c(al, 1 - al))
    plot(r$tgrid, r$beta, type = "l", lwd = 2, ylim = range(bp, bn, r$beta), xlab = "t", ylab = expression(beta[tau](t)))
    matlines(r$tgrid, t(bp), lty = 2, lwd = 2, col = 1); matlines(r$tgrid, t(bn), lty = 3, lwd = 2, col = 1)
    legend("topright", c("True", "Para", "Np"), lty = 1:3, lwd = 2, bty = "n")
    dev.off()
    cat(sprintf("N=%d tau=%.2f B=%d: truth inside Para band at %d/51 points, Np band at %d/51; mean width Para %.2f Np %.2f\n",
      r$N, r$taus[j], dim(bt)[4], sum(r$beta >= bp[1, ] & r$beta <= bp[2, ]), sum(r$beta >= bn[1, ] & r$beta <= bn[2, ]),
      mean(bp[2, ] - bp[1, ]), mean(bn[2, ] - bn[1, ])))
  }
}

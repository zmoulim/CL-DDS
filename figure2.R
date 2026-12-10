## Figure 2 of the paper: cumulative claims by development age (RAA, GenIns, MW2014)
library(ChainLadder)

plot_tri <- function(tri, title, scale = 1, unit = "") {
  tri <- unclass(tri) / scale; n <- nrow(tri)
  cols <- hcl.colors(n, "Dark 3")
  matplot(t(tri), type = "b", pch = 16, cex = 0.6, lty = 1, col = cols,
          xlab = "", ylab = "", main = title,
          xlim = c(1, ncol(tri) + 1.2), las = 1)
  title(xlab = "Development age", line = 2.3)
  title(ylab = paste0("Cumulative claims amount", unit), line = 3.4)
  last <- apply(tri, 1, function(x) max(which(!is.na(x))))
  text(last + 0.35, tri[cbind(1:n, last)], labels = rownames(tri),
       col = cols, cex = 0.6, adj = 0)
}

png("Rplot_triangle.png", width = 3000, height = 1100, res = 300)
par(mfrow = c(1, 3), mar = c(4, 5, 2.2, 1), mgp = c(2.3, 0.7, 0))
plot_tri(RAA,    "RAA")
plot_tri(GenIns, "GenIns", 1e6, " (millions)")
plot_tri(MW2014, "MW2014")
dev.off()

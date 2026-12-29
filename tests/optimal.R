library(DSMA)
mask <- outer(1:8, 1:8, function(i, j) (j - i) %% 8 < 3)
Y <- matrix(NA_real_, 8, 8)
Y[which(t(mask), arr.ind = TRUE)[, 2:1]] <- c(
  210,225,240, 255,270,230, 235,260,215, 290,255,280,
  220,245,230, 265,250,285, 235,240,270, 250,260,275)
a <- dsma_optimal_matrix(mask)
b <- dsma_interval_compare(Y)
print(b)
stopifnot(abs(a$certificate$trace - 0.33028932135) < 1e-7,
          abs(b$low[4] - 230.43727) < 0.001,
          abs(b$high[4] - 268.72939) < 0.001,
          max(abs(rowSums(a$Q))) < 1e-10,
          min(eigen(a$Q, symmetric = TRUE)$values) > -1e-10)
p <- which(mask, arr.ind = TRUE)
d <- data.frame(person = p[,1], ad = p[,2], ms = Y[p])
stopifnot(abs(dsma_optimal_interval(d, "ms", "person", "ad")$low - b$low[4]) < .001,
          nrow(dsma_interval_compare(d, "ms", "person", "ad")) == 4,
          !dsma_design_check(mask[-1,])$eligible,
          !dsma_design_check(mask & row(mask) != col(mask) - 1)$eligible,
          !dsma_design_check(outer(rep(1:2,each=2),rep(1:2,each=2),"=="))$eligible,
          inherits(try(dsma_optimal_interval(rbind(d,d), "ms", "person", "ad"),
                       silent=TRUE), "try-error"))
a$Q[1,1] <- 1
stopifnot(!dsma_optimality_check(a)$passed)
full <- matrix(TRUE, 4, 4)
stopifnot(abs(dsma_optimal_matrix(full,.9)$certificate$trace -
              stats::qt(.95,3)^2 * 2/16) < 1e-7,
          dsma_optimal_matrix(matrix(TRUE,2,2))$certificate$passed)
pdf(NULL)
angles <- dsma_plot_geometry(mask)
dev.off()
stopifnot(nrow(angles) == 7, all(angles$radians > 0))

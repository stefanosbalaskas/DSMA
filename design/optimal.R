library(DSMA)
for (d in c(2,3,7,8)) {
  mask <- outer(1:8,1:8,function(i,j) (j-i)%%8 < d)
  fit <- dsma_optimal_matrix(mask)
  write.table(fit$Q, paste0("optimal", d, ".csv"), sep=",",
              row.names=FALSE, col.names=FALSE)
}

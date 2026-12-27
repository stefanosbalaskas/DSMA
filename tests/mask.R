library(DSMA)
x <- matrix(c(1,4,8,2,7,5,3,9,10,6,2,1),4)
a <- dsma_mask_interval(x)
stopifnot(isTRUE(all.equal(a$intervals$variance[1],dsma_cross_interval(x)$variance[2])))
x[1,1] <- NA
z <- dsma_mask_interval(x)
stopifnot(!anyDuplicated(z$matched[,1]),!anyDuplicated(z$matched[,2]),
  isTRUE(all.equal(unname(stats::t.test(x[z$matched])$conf.int[1]),z$intervals$low[3])))
stopifnot(!any(dsma_mask_interval(matrix(1,4,4))$intervals$valid),
          dsma_mask_interval(matrix(c(-1,1,1,-1),2))$intervals$variance[1]<0)
for(law in c("normal","heavy_tail","skewed")) {
  set.seed(91)
  state <- .Random.seed
  r <- dsma_mask_stress(!is.na(x),law=law,B=40,keep=TRUE)
  stopifnot(identical(state,.Random.seed),nrow(r$draws)==40,
            all(r$summary$valid+r$summary$invalid==40))
}
stopifnot(inherits(try(dsma_mask_interval(diag(3)+NA_real_),silent=TRUE),"try-error"),
  inherits(try(dsma_mask_stress(diag(3)>0),silent=TRUE),"try-error"))

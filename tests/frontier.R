library(DSMA)
mask <- outer(1:8, 1:8, function(i, j) (j - i) %% 8 < 3)
Y <- matrix(NA_real_, 8, 8)
Y[which(t(mask), arr.ind = TRUE)[, 2:1]] <- c(
  210,225,240, 255,270,230, 235,260,215, 290,255,280,
  220,245,230, 265,250,285, 235,240,270, 250,260,275)
w <- dsma_optimal_workflow(Y, grid=4)
a <- w$capped
stopifnot(abs(a$risk$trace-.3322852)<1e-6,
  abs(a$risk$factor_ratio-1.01)<1e-6, all(diff(w$frontier$trace)<1e-6),
  max(abs(rowSums(a$Q)))<1e-10, min(w$triangle$coverage)>.95-1e-9,
  abs(w$equal$risk$trace-.3405161)<1e-6,
  w$cv1$trace[2]>w$cv1$trace[3],abs(diff(w$cv1$factor_ratio[2:3]))<1e-8,
  abs(dsma_selection_risk()$selected-.06881790517)<1e-9)
f <- tempfile(fileext=".pdf")
grDevices::pdf(f)
plot(w)
grDevices::dev.off()
stopifnot(file.info(f)$size>0)
unlink(f)
m <- matrix(1:4,2)
u <- dsma_optimal_workflow(m,beta=1,grid=2)
stopifnot(abs(u$cv1$trace[1]-u$cv1$trace[4])<1e-6,
  min(u$triangle$coverage)>.95-1e-9,
  inherits(try(dsma_risk_frontier(mask,.9),silent=TRUE),"try-error"),
  inherits(try(dsma_selection_risk(1),silent=TRUE),"try-error"),
  inherits(try(dsma_equal_allocation(Y[-1,]),silent=TRUE),"try-error"))
ij <- which(mask,arr.ind=TRUE)
d <- data.frame(id=ij[,1],ad=ij[,2],ms=Y[ij])
stopifnot(abs(dsma_equal_allocation(d,"ms","id","ad")$interval$low-w$equal$interval$low)<1e-6)
tight <- dsma_risk_frontier(outer(1:10,1:10,function(i,j) (j-i)%%10<2),1.0001)
stopifnot(abs(tight$gap)<1e-5,abs(tight$factor_ratio-1.0001)<1e-8)

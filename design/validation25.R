library(DSMA)
masks <- list(full=matrix(TRUE,8,6),
  uneven=outer(1:8,1:6,function(i,j) j<=2+i%%5),
  sparse=outer(1:16,1:10,function(i,j) (i+3*j)%%10<3))
results <- draws <- fixtures <- intervals <- list()
k <- 0
for(nm in names(masks)) {
  mask <- masks[[nm]]
  x <- matrix(sin(seq_along(mask)*1.31)+row(mask)*.17+col(mask)*.23,nrow(mask))
  x[!mask] <- NA
  z <- dsma_mask_interval(x)
  sel <- matrix(FALSE,nrow(x),ncol(x))
  sel[z$matched] <- TRUE
  fixtures[[nm]] <- data.frame(design=nm,i=row(x)[mask],j=col(x)[mask],y=x[mask],matched=sel[mask])
  intervals[[nm]] <- data.frame(design=nm,z$intervals)
  for(s in c(0,.1,1)) for(law in c("normal","heavy_tail","skewed")) {
    k <- k+1
    r <- dsma_mask_stress(mask,c(s,s,1),law=law,B=10000,seed=2500+k,keep=TRUE)
    results[[k]] <- data.frame(cell=k,design=nm,r$summary)
    draws[[k]] <- data.frame(cell=k,r$draws)
  }
}
tab <- do.call(rbind,results)
stopifnot(nrow(tab)==81,all(tab$valid+tab$invalid==10000))
write.csv(tab,"validation25.csv",row.names=FALSE)
write.csv(do.call(rbind,fixtures),"fixture25.csv",row.names=FALSE)
write.csv(do.call(rbind,intervals),"interval25.csv",row.names=FALSE)
con <- gzfile("draws25.csv.gz","wt")
write.csv(do.call(rbind,draws),con,row.names=FALSE)
close(con)
print(tab[tab$law=="normal",c("design","person_sd","method","used","invalid","coverage","power")])
cat("MASK25 270000 matrices\n")
print(sessionInfo())

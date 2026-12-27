library(DSMA)
laws <- c("normal","heavy_tail","skewed","heterogeneous")
designs <- data.frame(persons=c(8,24,48),items=c(6,12,24),component=c(.1,1,1))
summaries <- draws <- list()
for(j in 1:3) for(law in laws) {
  k <- length(draws)+1
  d <- designs[j,]
  a <- dsma_stress(d$persons,d$items,c(d$component,d$component,1),law=law,
    B=10000,seed=2400+k,keep=TRUE)
  summaries[[k]] <- data.frame(cell=k,a$summary)
  draws[[k]] <- data.frame(cell=k,a$draws)
}
tab <- do.call(rbind,summaries)
stopifnot(nrow(tab)==36,all(tab$valid+tab$invalid==10000),
  all(is.finite(tab$type1)),all(tab$valid>5000))
write.csv(tab,"validation24.csv",row.names=FALSE)
con <- gzfile("draws24.csv.gz","wt")
write.csv(do.call(rbind,draws),con,row.names=FALSE)
close(con)
print(tab[,c("persons","items","law","method","invalid","type1","coverage","power")],digits=5)
cat("MONTECARLO",sum(tab$B)/3,"datasets\n")

set.seed(240)
m <- matrix(rnorm(120),12,10)+rnorm(12)+rep(rnorm(10),each=12)
write.csv(m,"matrix24.csv",row.names=FALSE)
write.csv(dsma_cross_interval(m),"interval24.csv",row.names=FALSE)

# Empirical prediction tasks with whole subjects held out.
plant <- as.data.frame(CO2)
growth <- as.data.frame(nlme::Oxboys)
datasets <- list(CO2=data.frame(id=as.integer(plant$Plant),x=plant$conc,y=plant$uptake),
  Oxboys=data.frame(id=as.integer(growth$Subject),x=growth$age,y=growth$height))
scores <- list()
for(nm in names(datasets)) {
  z <- datasets[[nm]]
  z$extra <- if(nm=="CO2") log(z$x) else z$x^2
  rules <- list(linear="x",expanded=c("x","extra"))
  fit <- dsma_model_compare(z,"y",rules,folds=4,participant="id",seed=240)
  p <- fit$tables$predictions
  z$fold <- p$fold[p$model=="linear"]
  stopifnot(all(vapply(split(z$fold,z$id),function(v) length(unique(v))==1,logical(1))))
  z$linear <- p$predicted[p$model=="linear"]
  z$expanded <- p$predicted[p$model=="expanded"]
  write.csv(z,paste0(nm,"24.csv"),row.names=FALSE)
  a <- dsma_benchmark(z$y,z[c("linear","expanded")],"linear",z$id,"group")
  scores[[nm]] <- data.frame(dataset=nm,a$tables$scores)
}
write.csv(do.call(rbind,scores),"applications24.csv",row.names=FALSE)
print(do.call(rbind,scores))

# Include construction of score and sensitivity tables, excluding simulation and I/O.
benchmark <- function(n) {
  group <- rep(seq_len(n/10),each=10)
  y <- rnorm(n)
  p <- data.frame(A=y+rnorm(n),B=y+rnorm(n,sd=.85),C=y+rnorm(n,sd=.75))
  run <- function() dsma_benchmark(y,p,"A",group,"group")
  a <- run()
  times <- replicate(7,unname(system.time(for(i in 1:3) run(),gcFirst=TRUE)["elapsed"])/3)
  data.frame(rows=n,groups=n/10,models=3,iterations=7,median_ms=1000*median(times),
    min_ms=1000*min(times),max_ms=1000*max(times),result_bytes=as.numeric(object.size(a)))
}
performance <- do.call(rbind,lapply(c(1000L,10000L,100000L),benchmark))
write.csv(performance,"performance24.csv",row.names=FALSE)
print(performance)
print(sessionInfo())

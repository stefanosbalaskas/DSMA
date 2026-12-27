library(DSMA)
mask <- matrix(as.logical(c(1,0,1,1,0,1,1,0,1,1,0,0,1,0,0,0)),4,byrow=TRUE)
m <- dsma_matching_compare(mask,diag(4))
stopifnot(all(m$used==c(3,4,4)),nrow(dsma_matching_compare(mask))==2,
          all(dsma_matching(matrix(TRUE,4,4),"weighted",diag(4))$person==1:4))
x <- matrix(1:16,4)
x[!mask] <- NA
z <- dsma_matching_sensitivity(x,B=4)
stopifnot(z$unique_sets==1,nrow(z$rows)==4)
fit <- lme4::lmer(Reaction~Days+(1|Subject),lme4::sleepstudy)
s <- dsma_satterthwaite(fit,"Days")
k <- dsma_kenward_roger(fit,c(0,1))
stopifnot(abs(s$df-161)<.01,abs(k$df-161)<.01,abs(k$estimate-10.46729)<.001)
r <- dsma_inference_compare(fit,"Days",B=9,seed=12)
stopifnot(nrow(r$rows)==4,nrow(dsma_inference_plot(r))==4,
  dsma_inference_report(r)$failures$invalid==0,
  identical(r$bootstrap$draws,dsma_boot_test(fit,"Days",9,seed=12)$draws),
  nrow(dsma_df_diagnostics(fit,"Days"))==3)
d <- dsma_contrast_inference(fit,rbind(c(0,1),c(1,5)))
stopifnot(all(d$holm>=d$p),nrow(d)==6,
  nrow(dsma_boot_calibrate(fit,"Days",c(3,5),rhs=s$estimate)$history)==1,
  inherits(try(dsma_fixed_tests(fit,"bad"),silent=TRUE),"try-error"))
stopifnot(nrow(dsma_matching_plot(mask))==4)
for(code in 1:511) {
  graph <- matrix(as.logical(intToBits(code)[1:9]),3)
  a <- dsma_matching(graph)
  full <- any(vapply(list(c(1,2,3),c(1,3,2),c(2,1,3),c(2,3,1),c(3,1,2),c(3,2,1)),
    function(j) all(graph[cbind(1:3,j)]),logical(1)))
  stopifnot((nrow(a)==3)==full)
}

library(DSMA)
internal <- function(name) getFromNamespace(name,"DSMA")
reject <- function(expr,msg) {
  result <- tryCatch(expr,error=conditionMessage)
  stopifnot(identical(result,msg))
}
reject(internal("checked_zero")(list(converged=FALSE)),"Fit failed")
reject(internal("checked_survival")(list(fail=TRUE)),"Fit failed")
reject(internal("checked_interval")(list(scale=1,var=diag(c(1,0)),coefficients=1)),
  "Unstable interval fit")
reject(internal("checked_predictions")(c(1,Inf)),"Nonfinite predictions")
reject(internal("dispersion_fit")(18,2),"Dispersion boundary")
reject(internal("verify_nnls")(rep(1,5),rep(-1,5),1e-7),"Nonnegative optimum failed verification")
reject(internal("word_convert")("pandoc","in","out",function(...) 1L),"Word conversion failed")
result <- internal("capture_fit")({warning("singular"); 42})
stopifnot(result$fit==42,identical(result$notes,"singular"),
          is.null(internal("screen_scores")(list(),c(1,NaN))))

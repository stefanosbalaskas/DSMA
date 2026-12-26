library(DSMA)
set.seed(10)
before <- .Random.seed
a <- dsma_audit(faithful,"eruptions",list(
  fit=function(d,r) dsma_fit(d$eruptions,families="norm",B=9),
  specs=function(d,r) {
    y <- d$eruptions
    dsma_robustness(data.frame(estimate=mean(y),se=sd(y)/sqrt(length(y)),
      df=length(y)-1,estimand="mean",scale="minutes"),3.5)
  },
  bad=function(d,r) stop("failure <test>"),
  after=function(d,r) {warning("check"); data.frame(x=runif(1))}),
  assumptions="A & B")
stopifnot(identical(before,.Random.seed),
  identical(a$register$status,c("ok","ok","review","review","failed","review")))
y <- faithful$eruptions
f <- a$tables[["fit evidence"]]
z <- a$tables[["specs evidence"]]
err <- c(f$logLik-as.numeric(logLik(lm(y~1))), f$AIC-AIC(lm(y~1)),
  c(z$low,z$high)-as.numeric(t.test(y)$conf.int),
  z$p_lower-t.test(y,mu=-3.5,alternative="greater")$p.value,
  z$p_upper-t.test(y,mu=3.5,alternative="less")$p.value)
print(err)
stopifnot(length(err)==6, max(abs(err))<1e-8)
dir <- tempfile()
word <- nzchar(Sys.which("pandoc"))
files <- dsma_report(a,dir,c("html","pdf","json","replay",if(word) "docx"))
path <- function(s) file.path(dir,paste0("audit.",s))
h <- readLines(path("html"))
stopifnot(any(grepl("failure &lt;test&gt;",h)),any(grepl("Explore specifications",h)),
  any(grepl("data:image/png",h)),rawToChar(readBin(path("pdf"),"raw",4))=="%PDF",
  identical(jsonlite::fromJSON(path("json"))$register$status,a$register$status),
  inherits(try(dsma_report(a,dir),silent=TRUE),"try-error"))
if(word) {
  parts <- unzip(path("docx"),list=TRUE)$Name
  stopifnot("word/document.xml" %in% parts,any(grepl("^word/media/",parts)))
}
(function(){
  old <- setwd(dir)
  on.exit(setwd(old))
  source("replay.R",local=TRUE)
  stopifnot(identical(audit$tables,a$tables))
})()
unlink(dir,recursive=TRUE)

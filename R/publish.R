dsma_interpret <- function(x,digits=3L) {
  stopifnot(inherits(x,"dsma_flow"),length(digits)==1,digits%in%0:10)
  t <- x$tables
  fmt <- function(v) formatC(v,format="f",digits=digits)
  note <- paste("The analysis used",x$n,"input rows.")
  if(!is.null(t$intervals)) {
    z <- t$intervals
    note <- c(note,paste0(z$label," estimates ",fmt(z$estimate),
      " [",fmt(z$low),", ",fmt(z$high),"]."))
  }
  if(!is.null(t[["test"]])) note <- c(note,paste("The",t$test$alternative,"test",
    if(t$test$supported) "met" else "did not meet","the specified criterion at alpha",
    t$test$alpha,"with p =",signif(t$test$p,4)))
  if(!is.null(t$decision)) note <- c(note,paste("Interval classification was",
    t$decision$conclusion,"at margin",t$decision$margin))
  if(!is.null(t$summary$tau2)) note <- c(note,paste("Estimated between-study variance was",
    fmt(t$summary$tau2),"and I-squared was",fmt(t$summary$I2),"percent."))
  if(!is.null(t$scale$omega)) note <- c(note,paste(t$scale$factor,"had omega",
    fmt(t$scale$omega),"and AVE",fmt(t$scale$AVE)))
  if(!is.null(t$scores$RMSE)) note <- c(note,paste(t$scores$model,"had out-of-fold RMSE",
    fmt(t$scores$RMSE)))
  if(!is.null(t$assessment)) note <- c(note,paste("Overall assessment for",
    t$assessment$term,"using",t$assessment$covariance,"was",t$assessment$status))
  if(!is.null(t$qualification)) note <- c(note,paste(sum(t$qualification$eligible),
    "of",nrow(t$qualification),"candidates eligible for predictive ranking."))
  unique(c(note,x$warnings))
}

dsma_publication <- function(x,title="Statistical results",digits=3L) {
  stopifnot(length(title)==1,is.character(title),nzchar(title),!is.na(title))
  text <- dsma_interpret(x,digits)
  x$title <- title
  x$tables$interpretation <- data.frame(statement=text)
  x
}

dsma_dashboard <- function(x,file) {
  stopifnot(inherits(x,"dsma_flow"),!file.exists(file))
  folder <- tempfile()
  on.exit(unlink(folder,recursive=TRUE))
  dsma_report(x,folder,"html")
  html <- readLines(file.path(folder,"audit.html"),warn=FALSE,encoding="UTF-8")
  controls <- '<meta name="viewport" content="width=device-width, initial-scale=1">
<style>nav{position:sticky;top:0;padding:1rem;background:#103d48;color:white;z-index:5}
nav input,nav select{padding:.45rem;max-width:95%}section{margin-bottom:2rem}
th{cursor:pointer}nav label{display:inline-block;margin:.25rem}</style>
<nav><label>Table <select id="table19"><option value="all">All tables</option></select></label>
<label>Find <input type="search" id="find19"></label><output id="count19" aria-live="polite"></output></nav>'
  script <- '<script>
(function(){
const tables=Array.from(document.querySelectorAll("section"));
const menu=document.getElementById("table19"),query=document.getElementById("find19");
tables.forEach((s,i)=>{
menu.add(new Option(s.querySelector("h2").textContent,String(i)));
s.querySelectorAll("th").forEach((h,k)=>{
const b=document.createElement("button");b.textContent=h.textContent;h.replaceChildren(b);
let dir=1;
b.onclick=()=>{
const body=s.querySelector("tbody");
const compare=(a,b)=>a!=="" && b!=="" && Number.isFinite(Number(a)) && Number.isFinite(Number(b)) ? Number(a)-Number(b) : a.localeCompare(b,undefined,{numeric:true});
Array.from(body.rows).sort((a,b)=>dir*compare(a.cells[k].textContent,b.cells[k].textContent)).forEach(r=>body.appendChild(r));
dir=-dir;
};
});
});
function update(){
let count=0;
tables.forEach((s,i)=>{
s.hidden=menu.value!=="all" && menu.value!==String(i);
s.querySelectorAll("tbody tr").forEach(r=>{
r.hidden=!r.textContent.toLowerCase().includes(query.value.toLowerCase());
if(!s.hidden && !r.hidden)count++;
});
});
document.getElementById("count19").textContent=count+(count===1?" row":" rows");
}
menu.onchange=query.oninput=update;update();
})();
</script>'
  html <- sub("<body>",paste0("<body>",controls),html,fixed=TRUE)
  html <- sub("</body>",paste0(script,"</body>"),html,fixed=TRUE)
  writeLines(html,file,useBytes=TRUE)
  invisible(file)
}

tex_table <- function(d) {
  escape <- function(x) {
    special <- c("\\","{","}","&","%","$","#","_","~","^")
    repl <- c("\\textbackslash{}","\\{","\\}","\\&","\\%","\\$","\\#","\\_",
      "\\textasciitilde{}","\\textasciicircum{}")
    vapply(strsplit(gsub("[\r\n]"," ",as.character(x)),""),function(s) {
      j <- match(s,special)
      s[!is.na(j)] <- repl[j[!is.na(j)]]
      paste(s,collapse="")
    },character(1))
  }
  line <- function(x) paste0(paste(escape(x),collapse=" & ")," \\\\")
  c(paste0("\\begin{tabular}{",strrep("l",ncol(d)),"}"),line(names(d)),"\\hline",
    vapply(seq_len(nrow(d)),function(i) line(unlist(d[i,,drop=FALSE],use.names=FALSE)),character(1)),
    "\\end{tabular}")
}

dsma_export <- function(x,directory,formats=c("docx","xlsx","html","pdf","svg",
                        "tiff","png","tex","csv","json"),plots=x$plots,dpi=300L) {
  stopifnot(inherits(x,"dsma_flow"),length(formats)>0,
    all(formats%in%c("docx","xlsx","html","pdf","svg","tiff","png","tex","csv","json")),
    all(plots%in%x$plots),length(plots)>0,length(dpi)==1,dpi>=72,dpi<=1200,
    !file.exists(directory)||dir.exists(directory)&&
    !length(list.files(directory,all.files=TRUE,no..=TRUE)))
  if(!dir.exists(directory)) dir.create(directory,recursive=TRUE)
  dest <- function(n) file.path(directory,n)
  reports <- intersect(formats,c("docx","pdf","json"))
  if(length(reports)) dsma_report(x,directory,reports)
  if("html"%in%formats) dsma_dashboard(x,dest("dashboard.html"))
  tables <- x$tables
  names(tables) <- sprintf("%02d_%s",seq_along(tables),substr(gsub("[^A-Za-z0-9]","_",names(tables)),1,25))
  if("xlsx"%in%formats) writexl::write_xlsx(tables,dest("tables.xlsx"))
  for(n in names(tables)) {
    d <- tables[[n]]
    if("csv"%in%formats) {
      for(j in seq_along(d)) if(is.character(d[[j]])||is.factor(d[[j]]))
        d[[j]] <- sub("^([[:space:]]*[=+@-])","'\\1",as.character(d[[j]]))
      utils::write.csv(d,dest(paste0(n,".csv")),row.names=FALSE,fileEncoding="UTF-8")
    }
    if("tex"%in%formats) writeLines(tex_table(tables[[n]]),dest(paste0(n,".tex")))
  }
  for(ext in intersect(formats,c("svg","tiff","png"))) for(k in plots) {
    path <- dest(paste0(k,".",ext))
    switch(ext,svg=svglite::svglite(path,width=7,height=5),
      tiff=ragg::agg_tiff(path,width=7,height=5,units="in",res=dpi,compression="lzw"),
      png=ragg::agg_png(path,width=7,height=5,units="in",res=dpi))
    tryCatch(graphics::plot(x,type=k),finally=grDevices::dev.off())
  }
  invisible(list.files(directory,full.names=TRUE))
}

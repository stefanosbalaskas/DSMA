audit_escape <- function(s) {
  s <- gsub("&","&amp;",as.character(s),fixed=TRUE)
  gsub(">","&gt;",gsub("<","&lt;",s,fixed=TRUE),fixed=TRUE)
}

audit_html <- function(x,tables,meta,images) {
  tag <- function(t,s) paste0("<",t,">",audit_escape(s),"</",t,">")
  out <- c('<!DOCTYPE html><html lang="en"><meta charset="utf-8">',
    tag("title",x$title),
    '<style>body{font:16px/1.5 system-ui;color:#183541;max-width:1100px;margin:4% auto;padding:1rem}h2{color:#00675e}section{overflow:auto}table{border-collapse:collapse;font-variant-numeric:tabular-nums}th,td{padding:7px 12px;border-bottom:1px solid #d5e0df;text-align:left}th{background:#e5f4ef}img,svg{max-width:100%}button,select{padding:8px}tr:hover{background:#effaf8}circle:hover,circle:focus{fill:#c55025}</style><body>',
    tag("h1",x$title),tag("p",meta))
  for(n in names(tables)) {
    a <- tables[[n]]
    out <- c(out,"<section>",tag("h2",n),"<table><thead><tr>",tag("th",names(a)),
      "</tr></thead><tbody>",vapply(seq_len(nrow(a)),function(i)
        paste0("<tr>",paste(tag("td",vapply(a,function(v)
          paste(as.character(v[i]),collapse=" "),character(1))),collapse=""),"</tr>"),
        character(1)),"</tbody></table></section>")
  }
  for(f in images) out <- c(out,paste0('<img alt="Audit diagnostics" src="data:image/png;base64,',
    jsonlite::base64_enc(readBin(f,"raw",n=file.size(f))),'">'))
  for(z in x$results) if(is.list(z)&&is.data.frame(z$rows)&&
     all(c("outcome","low","high","adjusted_p") %in% names(z$rows))) {
    d <- z$rows
    out <- c(out,'<div class="margin"><h2>Simultaneous decisions</h2>',
      '<label>Minimum difference <input type="number" step="any" value="0"></label>',
      '<p>Outcomes clearing this margin</p><output aria-live="polite"></output>',
      '<ul>',vapply(seq_len(nrow(d)),function(j) paste0('<li data-low="',
        as.numeric(d$low[j]),'">',audit_escape(d$outcome[j]),'</li>'),character(1)),
      '</ul></div>')
  }
  for(z in x$results) if(inherits(z,"dsma_robustness")) {
    d <- z$evidence
    out <- c(out,'<div class="curve"><h2>Explore specifications</h2><label>Decision <select><option>all</option>',
      tag("option",unique(d$decision)),'</select></label> <output>Focus a point for details</output><svg viewBox="0 0 820 290" width="100%"></svg>',
      '<script type="application/json">',as.character(jsonlite::toJSON(data.frame(
        row=seq_len(nrow(d)),d[,c("estimate","low","high","decision")]),digits=12)),'</script></div>')
  }
  c(out,'<script>
document.querySelectorAll(".margin").forEach(box=>{
const input=box.querySelector("input"),rows=box.querySelectorAll("li");
function update(){
let count=0;
rows.forEach(row=>{row.hidden=!(Number(row.dataset.low)>input.valueAsNumber);
if(!row.hidden)count++});
box.querySelector("output").textContent=Number.isFinite(input.valueAsNumber)?
count+" of "+rows.length:"Enter a finite margin";
}
input.oninput=update;update();
});
document.querySelectorAll(".curve").forEach(box=>{
const rows=JSON.parse(box.querySelector("script").textContent),svg=box.querySelector("svg"),sel=box.querySelector("select"),info=box.querySelector("output");
const lo=Math.min(0,...rows.map(r=>r.low)),hi=Math.max(0,...rows.map(r=>r.high)),Y=v=>260-230*(v-lo)/(hi-lo||1);
function add(t,a){const e=document.createElementNS("http://www.w3.org/2000/svg",t);for(const k in a)e.setAttribute(k,a[k]);svg.append(e);return e}
function draw(){svg.replaceChildren();let v=rows.filter(r=>sel.value==="all"||sel.value===r.decision).sort((a,b)=>a.estimate-b.estimate);
info.textContent=v.length+" specifications";
for(const y of new Set([lo,0,hi])){add("line",{x1:80,x2:810,y1:Y(y),y2:Y(y),stroke:"#aac1c4"});add("text",{x:2,y:Y(y)+5}).textContent=y.toPrecision(3)}
v.forEach((r,i)=>{let x=80+730*(i+.5)/v.length;add("line",{x1:x,x2:x,y1:Y(r.low),y2:Y(r.high),stroke:"#468183"});
let c=add("circle",{cx:x,cy:Y(r.estimate),r:6,fill:"#00675e",tabindex:0});
c.onfocus=c.onmouseenter=c.onclick=()=>info.textContent="Row "+r.row+" | "+r.decision+" | "+r.estimate+" ["+r.low+", "+r.high+"]"})}
sel.onchange=draw;draw()})
</script></body></html>')
}

dsma_report <- function(x,directory,formats=c("html","pdf","json")) {
  if(missing(directory)&&inherits(x,"dsma_cf")) return(dsma_distribution_report(x))
  if(!inherits(x,"dsma_audit")||!length(formats)||
     !all(formats %in% c("html","pdf","docx","json","replay"))) stop("Invalid report request")
  if(!dir.exists(directory)) dir.create(directory,recursive=TRUE)
  if(!dir.exists(directory)||length(list.files(directory,all.files=TRUE,no..=TRUE)))
    stop("Use a new or empty report directory")
  folder <- normalizePath(directory,winslash="/")
  file <- function(s) file.path(folder,s)
  tables <- c(list("Analysis register"=x$register,
    "Assumptions"=data.frame(statement=if(length(x$assumptions)) x$assumptions else "No assumptions supplied"),
    "Limitations and warnings"=data.frame(statement=x$limitations)),x$tables)
  meta <- paste("DSMA",x$version,"|",x$R,"| Rows",x$n,"| Seed",x$seed)
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp,recursive=TRUE))
  if("json" %in% formats) jsonlite::write_json(x[setdiff(names(x),c("results","inputs","values","fit","cloud"))],
      file("audit.json"),pretty=TRUE,digits=NA,auto_unbox=TRUE,na="string")
  if("replay" %in% formats) {
    saveRDS(x$inputs,file("inputs.rds"))
    writeLines(c("library(DSMA)",paste0('stopifnot(as.character(packageVersion("DSMA"))=="',x$version,'")'),
      paste0('audit <- do.call(',if(inherits(x,"dsma_flow")) x$constructor else "dsma_audit",
             ', readRDS("inputs.rds"))'),
      'print(audit$register)'),file("replay.R"))
    writeLines(utils::capture.output(utils::sessionInfo()),file("session.txt"))
  }
  if("pdf" %in% formats) {
    grDevices::pdf(file("audit.pdf"),width=11,height=8.5)
    tryCatch({
      for(n in names(tables)) {
        d <- tables[[n]]
        if(!ncol(d)) next
        lines <- unlist(lapply(split(seq_along(d),ceiling(seq_along(d)/4)),function(j)
          utils::capture.output(print(d[,j,drop=FALSE],row.names=FALSE,max=10000000))))
        lines <- unlist(lapply(lines,function(s) {
          i <- seq(1,max(1,nchar(s)),by=130)
          substring(s,i,i+129)
        }))
        for(i in seq(1,length(lines),by=36)) {
          graphics::par(mar=c(1,1,3,1))
          graphics::plot.new()
          graphics::title(main=paste(x$title,"/",n),sub=meta,cex.sub=.75)
          s <- lines[i:min(length(lines),i+35)]
          graphics::text(0,1-seq_along(s)/38,s,adj=0,family="mono",cex=.75)
        }
      }
      graphics::plot(x)
    },finally=grDevices::dev.off())
  }
  if(any(c("html","docx") %in% formats)) {
    grDevices::png(file.path(tmp,"panel%03d.png"),width=1800,height=1450,res=155)
    tryCatch(graphics::plot(x),finally=grDevices::dev.off())
    html <- audit_html(x,tables,meta,list.files(tmp,full.names=TRUE))
    path <- if("html" %in% formats) file("audit.html") else file.path(tmp,"audit.html")
    writeLines(enc2utf8(html),path,useBytes=TRUE)
    if("docx" %in% formats) {
      pandoc <- Sys.which("pandoc")
      if(!nzchar(pandoc)) stop("Install Pandoc on PATH for Word output")
      word_convert(pandoc,path,file("audit.docx"))
    }
  }
  invisible(list.files(folder,full.names=TRUE))
}

word_convert <- function(pandoc,path,output,runner=system2) {
  if(runner(pandoc,c("-f","html","-t","docx",shQuote(path),"-o",shQuote(output)))!=0)
    stop("Word conversion failed")
}

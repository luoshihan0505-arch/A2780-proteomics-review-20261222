# A2780 自测重建 | 从全新 R 会话运行，绝不加载项目启动文件或旧代码。
if (!isTRUE(l10n_info()[["UTF-8"]]) && .Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","Chinese_China.utf8"))
options(stringsAsFactors=FALSE,warn=1,digits=14,scipen=3)
args0 <- commandArgs(trailingOnly=TRUE)
mode0 <- if(length(args0))args0[1] else "pilot"
stopifnot(mode0 %in% c("pilot","screen","follow","present"))
code <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),winslash="/",mustWork=TRUE))
base <- dirname(dirname(code))
tag <- basename(code)
stopifnot(tag=="independent_20261221",basename(dirname(code))=="02_code")
libs <- c(file.path(base,"renv/library/windows/R-4.6",R.version$platform),file.path(dirname(dirname(dirname(base))),"RData/R-library/4.6"))
.libPaths(c(libs,.libPaths()))
stopifnot(normalizePath(here::here(),winslash="/")==base)
cfg <- yaml::read_yaml(file.path(code,"inputs.yml"))
proj <- yaml::read_yaml(file.path(base,"project.yml"))
stopifnot(identical(proj$project_id,basename(base)),identical(proj$effect_flag,cfg$fold),identical(proj$fdr,cfg$fdr))
suppressPackageStartupMessages({library(data.table);library(limma);library(fgsea);library(BiocParallel);library(digest)})
setDTthreads(2L)
invisible(Sys.setlocale("LC_COLLATE","C"))
options(datatable.print.nrows=15L)
out <- file.path(base,"03_outputs/exports",tag)
logroot <- file.path(base,"03_outputs/logs",tag)
manroot <- file.path(base,"03_outputs/manifest",tag)
stopifnot(dir.exists(out),dir.exists(manroot),dir.exists(logroot))
norm <- function(x)normalizePath(x, winslash="/",mustWork=TRUE)
sha <- function(x)digest::digest(file=x,algo="sha256",serialize=FALSE)
stopifnot(toupper(sha(file.path(code,"protocol.md")))==strsplit(readLines(file.path(out,"design.sha256"),n=1)," ")[[1]][1])
runid <- paste0(format(Sys.time(),"%Y%m%d_%H%M%S_"),sprintf("%04x",sample.int(65535,1)))
if(mode0 %in% c("pilot","screen")){
 root <- file.path(out,paste(mode0,runid,sep="_"))
 stopifnot(dir.create(root))
} else {
 stopifnot(length(args0)==2L,grepl("^screen_[0-9]{8}_[0-9]{6}_[a-f0-9]{4}$",args0[2]))
 root <- norm(file.path(out,args0[2]))
 stopifnot(dirname(root)==norm(out))
}
logfile <- file.path(logroot,paste0("run_",runid,".log"))
filelog <- file(logfile,open="wt",encoding="UTF-8")
sink(filelog,split=TRUE);sink(filelog,type="message")
cat("BEGIN ",format(Sys.time(),"%FT%T%z")," ",mode0," ",runid,"\n",root,"\n",paste(commandArgs(FALSE),collapse=" "),"\n")
# 所有表均按 run_id 隔离，文件写完后才在运行目录内改名。
path <- function(name) {
 stopifnot(grepl("^[A-Za-z0-9_][-a-zA-Z0-9_.]*$",name))
 file.path(root,name)
}
put <- function(t,name){
 p <- path(name); tmp <- paste0(p,".part")
 stopifnot(!file.exists(p),!file.exists(tmp))
 fwrite(t,tmp,sep="\t",quote="auto",na="NA",bom=TRUE,compress=if(grepl("[.]gz$",name))"gzip" else "none")
 stopifnot(file.rename(tmp,p))
}
readtab <- function(name)fread(path(name),encoding="UTF-8",na.strings="NA")
note <- function(txt,name) {
 p <- path(name);stopifnot(!file.exists(p));writeLines(enc2utf8(txt),paste0(p,".part"),useBytes=TRUE)
 stopifnot(file.rename(paste0(p,".part"),p))
}
record <- function(files,role){
 stopifnot(length(files)>0,all(file.exists(files)),all(file.size(files)>0))
 data.table(role=role,path=norm(files),bytes=file.size(files),sha256=vapply(files,sha,""))
}
runmodule <- function(name){
 stopifnot(grepl("^[0-9]{2}_[a-z]+[.]R$",name))
 message("MODULE ",name,"  ",format(Sys.time(),"%T"))
 sys.source(file.path(code,name),envir=.GlobalEnv,keep.source=FALSE)
}
# 原始运行的结果在后续步骤之前逐个验指纹。复查和排图严格在筛选结束后。
require_lock <- function(name){
 d=readtab(name)
 stopifnot(all(vapply(d$file,function(s)sha(path(s)),"")==d$sha256))
}
lock_files <- function(name,files){
 put(data.table(file=files,sha256=vapply(files,function(s)sha(path(s)),"")),name)
}
failed <- tryCatch({
 if(mode0 %in% c("pilot","screen")) {
  runmodule("01_inputs.R")
  if(mode0=="screen"){
   runmodule("02_models.R");runmodule("03_sets.R");runmodule("04_peptides.R");runmodule("05_decisions.R")
   lock_files("screen.lock.tsv",sort(list.files(root)))
  }
 }else if(mode0=="follow"){
  require_lock("screen.lock.tsv")
  runmodule("06_follow.R")
  lock_files("follow.lock.tsv",sort(list.files(root)))
 }else{
  require_lock("follow.lock.tsv");runmodule("07_present.R")
  lock_files("presentation.lock.tsv",sort(list.files(root)))
 }
 NULL
},error=function(e){message("ERROR: ",conditionMessage(e),"\n",paste(deparse(conditionCall(e)),collapse=" "));e})
print(sessionInfo());print(.libPaths())
cat(if(is.null(failed))"SUCCESS" else "FAILED",format(Sys.time(),"%FT%T%z"),"\n")
sink(type="message");sink();close(filelog)
manifest <- rbind(record(list.files(code,full.names=TRUE,pattern="[.](R|yml|md)$"),"code_or_design"),record(c(logfile,list.files(root,full.names=TRUE)),"output_or_log"))
manifest[,':='(run_id=runid,task=mode0,project_id=proj$project_id,reference_id=cfg$reference_id,timestamp=format(Sys.time(),"%FT%T%z"))]
fwrite(manifest,file.path(manroot,paste0("manifest_",runid,".tsv")),sep="\t",bom=TRUE)
if(!is.null(failed))quit(save="no",status=1)

# 全新 R 进程。计算端仅读代号输入、原定量模型配置与原 02–05 代码。
source("02_code/audit_20261222_1327/env.R",encoding="UTF-8")
invisible(list2env(readRDS(file.path(scratch,"coded.rds")),envir=.GlobalEnv))
stopifnot(all(grepl("^PZ[0-9]+$",xref$accession)),all(is.na(xref$gene)|grepl("^GZ[0-9]+$",xref$gene)))
put <- function(t,name)invisible(NULL)
runstep <- function(name){
 cat("START",name,format(Sys.time(),"%T"),"\n")
 sys.source(file.path(code,name),envir=.GlobalEnv)
}
runstep("02_models.R")
runstep("03_sets.R")
runstep("04_peptides.R")
runstep("05_decisions.R")
# 双向名单不使用前缘、候选名或冻结表，直接按预设专题相交。
inA <- gs[[cfg$focus[1]]]
inB <- gs[[cfg$focus[2]]]
results[,':='(in_org=gene %chin% inA,in_bind=gene %chin% inB)]
results[,member:=representative & (in_org|in_bind)]
results[,topic:=member & primary]
results[,strict:=topic & stable]
dump_table(results,"coded_results.tsv")
dump_table(gsea[,.(pathway,NES,pval,bh,size,lead_n)],"coded_sets.tsv")
f0 <- c("coded_results.tsv","coded_sets.tsv")
dump_table(data.table(file=f0,sha=sha(file.path(saved,f0))),"before_decode.tsv")
cat("Coded list saved before reading the lookup or any released numbers.\n")

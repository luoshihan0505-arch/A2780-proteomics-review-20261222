# 为隐去结果数，文件名和字段名中含实际计数的部分已换成描述性名称。
# 逐条精确检索本次双向专题的可用独有序列。工程根运行 Rscript --vanilla --encoding=UTF-8 02_code/audit_20261222_1327/05_sets_peptides.R
# 六列同修饰同电荷均检出，I/L 等同，按无修饰序列合并。仅在给定的搜索库中定义独有。
source("02_code/audit_20261222_1327/env.R",encoding="UTF-8")
setDTthreads(1L)
launch <- format(Sys.time(),"%Y%m%d_%H%M%S")
if(length(list.files(saved,pattern="^sets_pep_"))){
  saved <- file.path(saved,paste0("sets_repeat_pep_",launch))
  stopifnot(dir.create(saved,recursive=TRUE))
}
save_pep <- function(x,stem) {
  fn <- file.path(saved,paste0("sets_pep_",stem,".tsv"))
  part <- paste0(fn,".part")
  stopifnot(!file.exists(fn),!file.exists(part))
  fwrite(x,part,sep="\t",bom=TRUE,na="NA")
  stopifnot(file.rename(part,fn))
}
cat("START",launch,"\n")
print(sessionInfo())
s <- fread(file.path(code,"input_seal.tsv"),encoding="UTF-8")[role=="vendor"]
ref <- file.path(prj$reading_root,"资料","paper_screen_20261222_fig1A","topic_hits.tsv")
stopifnot(nrow(s)==5,all(file.exists(s$path)),all(file.size(s$path)==s$bytes),all(sha(s$path)==toupper(s$sha256)),file.size(ref)>0)
h <- fread(file.path(dirname(ref),"sha256.tsv"),encoding="UTF-8")
stopifnot(identical(sha(ref),toupper(h[file==basename(ref),sha256])))
save_pep(rbind(s[,.(path,bytes,sha256)],data.table(path=ref,bytes=file.size(ref),sha256=sha(ref))),"inputs")
m <- fread(ref,encoding="UTF-8")
stopifnot(!anyDuplicated(m$accession),!anyDuplicated(m$gene),!anyNA(m$accession))
pg <- fread(s$path[1])
pe <- fread(s$path[2])
pe[,pr_row:=.I+1L]
report <- readLines(s$path[5],encoding="UTF-8")
map <- grep("<tr><td[^>]*>FPEP[0-9]+-1A</td>",report,value=TRUE)
cells <- t(vapply(map,function(x)regmatches(x,gregexpr("(?<=>)[^<>]+(?=</td>)",x,perl=TRUE))[[1]],character(3)))
stopifnot(all(colnames(pg)[-1]==cells[,1]),all(colnames(pe)[6:11]==cells[,1]),all(pg[[1]][m$source_row-1L]==m$accession))
z <- cells[,3]=="A2780_DDP"
stopifnot(sum(z)==3L,sum(!z)==3L)
X <- as.matrix(pg[,2:7])
X[X<=0] <- NA_real_
tot <- colSums(X,na.rm=TRUE)
d <- function(y){
  a <- log2(sweep(y,2,max(tot)/tot,"*"))
  rowMeans(a[,z],na.rm=TRUE)-rowMeans(a[,!z],na.rm=TRUE)
}
m[,check_effect:=d(X[source_row-1L,])]
stopifnot(max(abs(m$effect-m$check_effect))<1e-10)
pe <- pe[Protein.Group%in%m$accession & Proteotypic==1]
stopifnot(!anyDuplicated(pe[,.(Protein.Group,Modified.Sequence,Precursor.Charge)]))
xx <- as.matrix(pe[,6:11])
pe <- pe[rowSums(is.finite(xx)&xx>0)==6]
pe[,pep:=chartr("I","L",Stripped.Sequence)]
fa <- readLines(s$path[3])
ishead <- startsWith(fa,">")
ids <- sub("^>sp[|]([^|]+)[|].*","\\1",fa[ishead])
seqs <- chartr("I","L",vapply(split(fa[!ishead],cumsum(ishead)[!ishead]),paste0,"",collapse=""))
stopifnot(length(ids)==length(seqs),!anyDuplicated(ids),all(m$accession%in%ids))
# 逐条字符串对全库做固定字符串搜索。分隔符避免跨蛋白匹配，同一蛋白出现多次仍计为同一所有者。
lib <- paste(seqs,collapse="|")
brk <- cumsum(nchar(seqs)+1L)
Q <- unique(pe$pep)
stopifnot(length(Q)>0L,all(grepl("^[A-Z]+$",Q)))
owners <- vapply(Q,function(q){
  x <- gregexpr(q,lib,fixed=TRUE)[[1]]
  if(x[1]==-1L) return(NA_character_)
  paste(ids[unique(findInterval(x,brk)+1L)],collapse=";")
},"")
pe[,matches:=owners[pep]]
pe[,kept:=!is.na(matches)&matches==Protein.Group]
cat("precursors",nrow(pe),"I/L-collapsed sequences",length(Q),"kept precursors",sum(pe$kept),"\n")
save_pep(pe[,.(pr_row,Protein.Group,Stripped.Sequence,Modified.Sequence,Precursor.Charge,pep,matches,kept)],"precursors")
qp <- pe[kept==TRUE,lapply(.SD,median),by=.(accession=Protein.Group,pep),.SDcols=6:11]
qp[,pep_fc:=d(as.matrix(qp[,3:8]))]
qp[,ref:=m$check_effect[match(accession,m$accession)]]
qp[,gene:=m$gene[match(accession,m$accession)]]
qp[,same:=sign(pep_fc)==sign(ref)]
stopifnot(!anyNA(qp$same))
save_pep(qp,"sequences")
agg <- qp[,.(n=.N,agree=sum(same),peptide_median_ratio=2^median(pep_fc),peptide_min_ratio=2^min(pep_fc),peptide_max_ratio=2^max(pep_fc)),by=accession]
out <- merge(m[,.(gene,accession,source_row,n_parent,n_ddp,ratio,n_seq,n_agree,peptides)],agg,by="accession",all.x=TRUE)
out[is.na(n),':='(n=0L,agree=0L)]
out[,consistent:=n==n_seq & agree==n_agree & peptides==(agree>=2L & agree*2L>n)]
stopifnot(nrow(out)==nrow(m),all(out$consistent))
save_pep(out,"summary")
cat("PASS",format(Sys.time()),nrow(out),"proteins compared",sum(out$consistent),"consistent",sum(out$n),"valid sequences",sum(out$agree),"same direction\n")


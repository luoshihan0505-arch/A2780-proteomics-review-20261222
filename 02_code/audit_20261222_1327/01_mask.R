# 本步骤读取公司交付和功能库，不读旧的差异、候选名单或画图文件。
source("02_code/audit_20261222_1327/env.R",encoding="UTF-8")
norm <- function(x) normalizePath(x,winslash="/",mustWork=TRUE)
out <- file.path(home,"03_outputs/exports/independent_20261221")
manroot <- file.path(home,"03_outputs/manifest/independent_20261221")
record <- function(files,role)data.table(role=role,path=norm(files),bytes=file.size(files),sha256=sha(files))
mode0 <- "screen"
put <- function(t,name) invisible(NULL)
ip <- fread(file.path(code,"input_seal.tsv"),encoding="UTF-8")
ip <- ip[role %chin% c("vendor","reference")]
stopifnot(all(sha(ip$path)==toupper(ip$sha256)))
sys.source(file.path(code,"01_inputs.R"),envir=.GlobalEnv)
# 不传递原名、公司行号或描述。保留多登录号标记和同名基因关系。所有顺序只用于此次可复算的压力测试。
set.seed(47231L)
random_codes <- function(keys,prefix){
  ids <- unique(keys[!is.na(keys)&nzchar(keys)])
  setNames(sprintf("%s%07d",prefix,sample.int(length(ids))),ids)
}
pmap <- random_codes(c(db$accession,xref$accession),"PZ")
gmap <- random_codes(db$gene,"GZ")
pcode <- function(a)unname(pmap[a])
gcode <- function(a)unname(gmap[a])
masked_db <- data.table(accession=pcode(db$accession),gene=gcode(db$gene),sequence=db$sequence)
m <- xref[,.(accession=pcode(accession),gene=gcode(gene),single,exclude)]
m[,group_id:=ifelse(single,accession,paste0(accession,";MULTI"))]
j <- sample.int(nrow(m))
m <- m[j];m[,source_row:=seq_len(.N)+1L]
key <- data.table(original=xref$accession[j],pseudo=m$accession,source=xref$source_row[j],proxy_row=m$source_row)
stopifnot(!anyNA(m$accession),!anyDuplicated(m$accession),identical(is.na(m$gene),is.na(xref$gene[j])))
saveRDS(key,file.path(scratch,"lookup.rds"))
# 独立落盘的前体矩阵只须保留单一登录号。多重归属行按原过滤逻辑不会进入独有序列核查。
px0 <- fread(fp["pr"],encoding="UTF-8",na.strings=c("","NA"))
px0[,Protein.Group:=pcode(Protein.Group)]
px0[is.na(Protein.Group),Protein.Group:="UNRESOLVED_MULTI"]
mpath <- file.path(scratch,"pr_mask.tsv")
fwrite(px0,mpath,sep="\t",na="NA")
gfiles <- file.path(scratch,paste0("sets_",seq_along(gmt),".gmt"))
for(k in seq_along(gmt)){
 parts <- strsplit(readLines(gmt[k],encoding="UTF-8",warn=FALSE),"\t",fixed=TRUE)
 encoded <- vapply(parts,function(z){
    a <- gcode(z[-(1:2)])
    paste(c(z[1],"ref",a[!is.na(a)],"ABSENT"),collapse="\t")
 },"")
 writeLines(encoded,gfiles[k],useBytes=TRUE)
}
mat0 <- pgmat[j,,drop=FALSE]
mat1 <- normmat[j,,drop=FALSE]
rownames(mat0) <- rownames(mat1) <- m$accession
saveRDS(list(pgmat=mat0,normmat=mat1,db=masked_db,pg=m[,.(Protein.Group=group_id)],xref=m,
   sampleinfo=sampleinfo,keys=keys,human=human,fac=fac,gmt=gfiles,fp=c(pr=mpath)),file.path(scratch,"coded.rds"))
cat("Coded data ready. N shuffled:",sum(key$source!=key$proxy_row),"\n")
dump_table(data.table(item=c("protocol","coded_input","precur",basename(gfiles)),sha=sha(c(file.path(home,"02_code",revtag,"protocol.md"),file.path(scratch,"coded.rds"),mpath,gfiles))),"coded_inputs.tsv")

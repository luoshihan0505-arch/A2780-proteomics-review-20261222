# 公开审阅副本。原脚本写死的项目值用 .review_fixed 占位，未附取值。校验条件保留，缺少私有输入时请仅阅读代码。
# 仅列出数值复算和集合敏感性分析。中间省略的两段在原文位置标明。
# 只读复查独立版。每次另开目录，不覆盖既有统计结果、规则或旧交付。
options(stringsAsFactors=FALSE,warn=1)
home <- normalizePath(getwd(),winslash="/",mustWork=TRUE)
thisfile <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),winslash="/",mustWork=TRUE)
tag <- basename(dirname(thisfile))
.libPaths(c(file.path(home,"renv/library/windows/R-4.6",R.version$platform),file.path(dirname(dirname(dirname(home))),"RData/R-library/4.6"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(limma);library(fgsea);library(BiocParallel)})
setDTthreads(2)
invisible(Sys.setlocale("LC_COLLATE","C"))
prj <- yaml::read_yaml("project.yml")
stopifnot(prj$project_id==basename(home))
opt <- prj$current_proteomics
code <- file.path(home,dirname(opt$entry))
cfg <- yaml::read_yaml(file.path(home,opt$inputs))
folder <- file.path(home,"03_outputs","exports",basename(code))
orig <- file.path(folder,opt$report_run_id)
outbase <- file.path(home,"03_outputs","exports",tag)
rid <- format(Sys.time(),"check_%Y%m%d_%H%M%S")
out <- file.path(outbase,rid)
stopifnot(dir.create(out))
path <- function(x)file.path(out,x)
put <- function(x,s){
 tmp <- paste0(path(s),".part");fwrite(x,tmp,sep="\t",na="NA",bom=TRUE)
 stopifnot(!file.exists(path(s)),file.rename(tmp,path(s)))
}
rd <- function(p)fread(p,encoding="UTF-8",na.strings="NA")
readtab <- function(n)rd(file.path(orig,n))
sha <- function(p) toupper(unname(tools::sha256sum(p)))
same <- function(x,y,tol=1e-10) isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tol))
cat("Running ",rid," from ",home,"\n")
cs <- rd(file.path(code,"code_seal.tsv"))
lock <- readtab("presentation.lock.tsv")
stopifnot(nrow(cs)==16L,all(sha(file.path(code,cs$file))==toupper(cs$sha256)),
          nrow(lock)==54L,all(sha(file.path(orig,lock$file))==toupper(lock$sha256)))
ins <- readtab("input_manifest.tsv")
use <- ins[role!="vendor_raw_header_cached_hash"]
stopifnot(nrow(use)==8,all(sha(use$path)==toupper(use$sha256)))
# 直接从公司矩阵构造模型，不读取既有的效应或排名作拟合输入。
pg <- rd(use[endsWith(path,"report.pg_matrix.tsv"),path])
s <- readtab("samples.tsv")
m <- as.matrix(pg[,s$instrument,with=FALSE])
m[!is.finite(m) | m<=0] <- NA_real_
P <- s$group=="A2780";D <- s$group=="A2780_DDP"
stopifnot(sum(P)==3,sum(D)==3,all(P!=D),nrow(pg)==.review_fixed[["n_input"]])
sc <- max(colSums(m,na.rm=TRUE))/colSums(m,na.rm=TRUE)
keep <- rowSums(!is.na(m[,P]))>=2 & rowSums(!is.na(m[,D]))>=2
ids <- sub(";.*","",pg$Protein.Group[keep]);stopifnot(!anyDuplicated(ids))
x <- m[keep,,drop=FALSE];rownames(x)<-ids
y <- log2(sweep(x,2,sc,"*"))
d <- readtab("decisions.tsv")[match(ids,accession)]
stopifnot(identical(d$accession,ids),nrow(d)==.review_fixed[["n_tested"]],same(d$source_row,which(keep)+1L),identical(d$group_id,pg$Protein.Group[keep]))
X <- cbind(intercept=1,ddp=as.integer(D))
Xtime <- cbind(X,t=s$minute-mean(s$minute))
getfit <- function(mat,design=X){
 f <- lmFit(mat,design); tt <- treat(f,lfc=log2(1.5),trend=TRUE,robust=TRUE)
 data.table(b=tt$coefficients[,2],p=tt$p.value[,2],q=p.adjust(tt$p.value[,2],"BH"))
}
a <- getfit(y);b <- getfit(log2(x));k <- getfit(sweep(log2(x),2,apply(log2(m),2,median,na.rm=TRUE)));u <- getfit(y,Xtime)
ok <- function(z) z$q<.05 & sign(z$b)==sign(a$b)
stopifnot(same(a$b,d$effect),same(a$p,d$threshold_p),same(a$q,d$threshold_bh),
          same(b$q,d$unscaled_bh),same(k$q,d$median_bh),same(u$q,d$time_bh))
# 前缘取自原始 fgsea 的成员列，另从 GMT 核对全集，不依赖预设人数。
gmt <- ins[role=="reference",path]
allg <- do.call(c,lapply(gmt,function(p){
 txt <- strsplit(readLines(p,warn=FALSE,encoding="UTF-8"),"\t",fixed=TRUE)
 setNames(lapply(txt,function(j)unique(j[-c(1,2)])),vapply(txt,"[","",1L))
}))
gsea <- readtab("gsea_all.tsv"); ff <- gsea[match(cfg$focus,pathway)]
stopifnot(all(ff$NES>0 & ff$bh<.05))
families <- allg[cfg$focus]
fronts <- strsplit(ff$lead,";",fixed=TRUE)
member <- d$representative & d$gene%in%unlist(families)
front <- d$representative & d$gene%in%unlist(fronts) & a$b>0
both <- d$representative & d$gene%in%intersect(fronts[[1]],fronts[[2]]) & a$b>0
completeone <- ok(a) & complete.cases(y) & !grepl(";",d$group_id,fixed=TRUE)
support <- completeone & d$n_agree>=2 & 2*d$n_agree>d$n_seq
leave <- vapply(1:6,function(i) {
 j <- setdiff(1:6,i); z <- y[,j,drop=FALSE]
 (rowMeans(z[,D[j]])-rowMeans(z[,P[j]]))*sign(a$b)>log2(1.5)
},logical(nrow(d)))
omitok <- unname(complete.cases(y) & rowSums(leave,na.rm=TRUE)==6)
other <- support & ok(b) & ok(k) & omitok
strict <- other & ok(u)
cat("Difference count raw strict mask:",sum(strict!=d$stable),"\n")
stopifnot(identical(support,d$supported),identical(strict,d$stable),identical(strict & front,d$focus_any),
          identical(strict & both,d$focus_both),identical(front,d$org_edge|d$bind_edge))
sets <- list(test=rep(TRUE,nrow(d)),treat=ok(a),complete_single=completeone,supported=support,supported_and_leave=support&omitok,
             median_and_unscaled=support & ok(b) & ok(k),also_leave=other,also_time=strict)
flow2 <- rbindlist(lapply(names(sets),function(n){
 h <- sets[[n]]
 data.table(stage=n,all_rows=sum(h),either_member=sum(h&member),higher_member=sum(h&member&a$b>0),
    lower_member=sum(h&member&a$b<0),either_edge=sum(h&front),both_edges=sum(h&both))
}))
print(flow2);put(flow2,"gates.tsv")
dv <- d[order(rank_p)]
d[,':='(org_member=representative & gene%in%families[[1]],bind_member=representative & gene%in%families[[2]],
      either_leading=front,both_leading=both,before_time=other,passes_time=ok(u),direction=ifelse(a$b>0,"higher","lower"))]
tab <- d[member][order(rank_p)]
put(tab,"all_members.tsv")
put(tab[stable==TRUE],"members_original_gate.tsv")
put(tab[before_time==TRUE],"members_time_as_sensitivity.tsv")
put(tab[before_time & !stable & either_leading],"lost_on_time.tsv")
print(tab[before_time & !stable & either_leading,.(gene,ratio,time_ratio,time_bh)])
cat("group vs time",cor(X[,2],s$minute)," overlap (GO / fronts) ",length(intersect(families[[1]],families[[2]])[intersect(families[[1]],families[[2]])%in%d[representative==TRUE,gene]]),sum(both),"\n")
print(tab[stable==TRUE & direction=="lower",.(gene,ratio,rank_p)])
# [公开节选省略旧图比对和具名蛋白亚型核查，原文件第 106–152 行。]
# CAMERA 方差假设的敏感性，保持其余条件一模一样。在同一背景也重做 GSEA。
rnk <- d[representative==TRUE & complete==TRUE][order(-signed_t,gene)]
mat <- y[match(rnk$accession,rownames(y)),]
rownames(mat) <- rnk$gene
sm <- lapply(allg,function(g)intersect(g,rnk$gene));sm <- sm[lengths(sm)>=15 & lengths(sm)<=500]
ix <- lapply(sm,match,table=rnk$gene)
pr <- readtab("camera_all.tsv")
stopifnot(nrow(mat)==.review_fixed[["n_complete_reps"]],length(sm)==.review_fixed[["n_complete_sets"]],setequal(names(sm),pr$pathway))
cr <- rbindlist(lapply(c(0,.005,.01,.02,NA_real_),function(rho){
 z <- limma::camera(mat,index=ix,design=X,contrast=2,inter.gene.cor=rho,trend.var=TRUE,sort=FALSE)
 z <- as.data.table(z,keep.rownames="pathway")
 z[,q:=p.adjust(PValue,"BH")]
 z[,rho_setting:=if(is.na(rho))"estimated" else as.character(rho)]
 if(!is.na(rho) && rho==.01)stopifnot(same(z$q,pr$bh[match(z$pathway,pr$pathway)]))
 z
}),fill=TRUE)
put(cr,"camera_full.tsv")
print(cr[pathway%chin%cfg$focus,.(pathway,NGenes,Direction,rho_setting,PValue,q)])
put(cr[pathway%chin%cfg$focus],"camera_focus.tsv")
# GSEA 使用相同完整行、同一 GO 检验家族。保留原排名统计量，再补算全部完整行重拟合排名。
run_enr <- function(tt){
  set.seed(cfg$seeds)
  gg <- fgseaMultilevel(pathways=sm,stats=sort(tt,decreasing=TRUE),minSize=15,maxSize=500,sampleSize=101,nPermSimple=10000,scoreType="std",gseaParam=1,eps=1e-20,BPPARAM=SerialParam(progressbar=FALSE,RNGseed=cfg$seeds))
  gg[,bh:=p.adjust(pval,"BH",n=length(sm))]
  gg[,leadingEdge:=vapply(leadingEdge,paste,"",collapse=";")]
  gg
}
g1 <- run_enr(setNames(rnk$signed_t,rnk$gene))
g2 <- run_enr(eBayes(lmFit(mat,X),trend=TRUE,robust=TRUE)$t[,2])
samebg <- rbindlist(list(restrict=g1,refit=g2),idcol="mode")
put(samebg,"gsea_complete.tsv")
print(samebg[pathway%in%cfg$focus,.(mode,pathway,NES,bh)])
cat("Accessions, R version, method\n");print(sessionInfo())
nextfiles <- list.files(out,full.names=TRUE)
put(data.table(file=basename(nextfiles),sha256=sha(nextfiles)),"results.sha256.tsv")
cat("AUDIT PASSED",rid,"\n")

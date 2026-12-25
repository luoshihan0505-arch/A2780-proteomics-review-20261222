# 公开审阅副本。原脚本写死的项目值用 .review_fixed 占位，未附取值。校验条件保留，缺少私有输入时请仅阅读代码。
# 为隐去结果数，文件名和字段名中含实际计数的部分已换成描述性名称。
# 原程序将各阶段预期人数写成固定向量，在统计之后用 identical 检验。这里保留检验调用。
# A2780 | 从公司矩阵检查全表，再从两个注释集重建双向专题。
# 项目根启动。只使用 12/21 独立重算版、原始定量矩阵、原始 GMT 与独立审查表。
options(stringsAsFactors=FALSE, warn=1)
.libPaths(c(file.path(getwd(),"renv/library/windows/R-4.6",R.version$platform),.libPaths()))
suppressPackageStartupMessages({library(data.table); library(limma)})
home <- here::here()
stopifnot(file.exists(file.path(home,"project.yml")))
pr <- yaml::read_yaml(file.path(home,"project.yml"))
stopifnot(pr$current_proteomics$report_run_id==.review_fixed[["run_id"]])
cfg <- yaml::read_yaml(file.path(home,pr$current_proteomics$inputs))
tag <- "paper_screen_20261222_fig1A"
src <- file.path(home,"02_code",tag)
out <- file.path(home,"03_outputs","exports",tag)
prev <- file.path(pr$reading_root,"资料","independent_20261221")
checkdir <- file.path(pr$reading_root,"资料","audit_20261221_1717")
gettab <- function(f) fread(file.path(prev,paste0(f,".tsv")),encoding="UTF-8")
put <- function(x,f) fwrite(x,file.path(out,paste0(f,".tsv")),sep="\t",bom=TRUE,na="NA")
matchhash <- function(path,hash) {
 stopifnot(all(file.exists(path)),all(tolower(as.character(tools::sha256sum(path)))==tolower(hash)))
}
hash <- gettab("delivery_sha256")
needed <- c("input_manifest","samples","decisions","ranking","gsea_all","gsea_focus","enrichment_walk","camera_all","ora_all")
v <- hash[match(paste0(needed,".tsv"),file)]
matchhash(file.path(prev,v$file),v$sha256)
man <- gettab("input_manifest")
vendor <- man[grepl("report.pg_matrix.tsv",path,fixed=TRUE)]
gmt <- man[role=="reference"]
stopifnot(nrow(vendor)==1,nrow(gmt)==3)
matchhash(c(vendor$path,gmt$path),c(vendor$sha256,gmt$sha256))
# 1 | 重新计算全矩阵，不使用专题成员名单来估计方差或校正多重检验。
s <- gettab("samples")
d <- gettab("decisions")
pg <- fread(vendor$path,encoding="UTF-8")
stopifnot(nrow(pg)==.review_fixed[["n_input"]],nrow(s)==6,identical(names(pg)[-1],s$instrument),!anyDuplicated(pg$Protein.Group))
ddp <- s$group=="A2780_DDP"
stopifnot(sum(ddp)==3,sum(s$group=="A2780")==3)
m <- as.matrix(pg[,-1,with=FALSE])
m[!is.finite(m) | m<=0] <- NA_real_
tot <- colSums(m,na.rm=TRUE)
mat <- log2(sweep(m,2,max(tot)/tot,"*"))
ok <- rowSums(is.finite(mat[,ddp]))>=2 & rowSums(is.finite(mat[,!ddp]))>=2
idx <- match(d$group_id,pg$Protein.Group)
stopifnot(identical(sort(idx),which(ok)), !anyDuplicated(d$accession),all(idx+1L==d$source_row))
z <- mat[idx,,drop=FALSE]
X <- model.matrix(~ddp)
fit <- lmFit(z,X)
tr <- treat(fit,lfc=log2(cfg$fold),trend=TRUE,robust=TRUE)
eb <- eBayes(fit,trend=TRUE,robust=TRUE)
qq <- p.adjust(tr$p.value[,2],method="BH")
err <- function(x,y) max(abs(x-y))
stopifnot(err(d$effect,tr$coefficients[,2])<1e-9,err(qq,d$threshold_bh)<1e-9,
          err(d$signed_t,eb$t[,2])<1e-7,all((qq<cfg$fdr)==d$primary),sum(d$primary)==.review_fixed[["n_primary"]])
cat("pg -> TREAT/BH max abs deviation",format(err(qq,d$threshold_bh),digits=4),"\n")
# 2 | 按覆盖度、平均 log2 强度和登录号选代表。留存所有发生歧义的专题条目。
d[,intensity:=rowMeans(z,na.rm=TRUE)]
r <- d[single & !is.na(gene) & nzchar(gene),.(accession,gene,coverage=n_parent+n_ddp,intensity)]
setorder(r,gene,-coverage,-intensity,accession)
choose <- r[!duplicated(gene)]
stopifnot(all((d$accession %chin% choose$accession)==d$representative))
rr <- d[representative==TRUE][order(-signed_t,gene)]
stopifnot(nrow(rr)==.review_fixed[["n_ranked"]],identical(rr$gene,gettab("ranking")$gene))
groups <- lapply(cfg$focus,function(term) {
 hits <- unlist(lapply(gmt$path,function(f) {
   a <- readLines(f,encoding="UTF-8",warn=FALSE)
   a[startsWith(a,paste0(term,"\t"))]
 }))
 stopifnot(length(hits)==1L)
 unique(strsplit(hits,"\t",fixed=TRUE)[[1]][-(1:2)])
})
# 3 | 检查 GSEA 使用的排序、累积富集分数与前缘；前缘仅显示，不影响主名单。
go <- gettab("gsea_all")
stopifnot(nrow(go)==.review_fixed[["n_sets"]],err(go$bh,p.adjust(go$pval,"BH"))<1e-8,sum(go$bh<.05)==.review_fixed[["n_significant_sets"]])
foc <- go[match(cfg$focus,pathway)]
walk <- gettab("enrichment_walk")
for(j in 1:2) {
 a <- walk[pathway==cfg$focus[j]][order(pos)]
 hit <- rr$gene %chin% groups[[j]]
 # 按当前 fgsea::prepareStats 的全局整数权重重建，避免浮点版曲线偏离实际峰值。
 raww <- abs(rr$signed_t)
 k <- 2^30/sum(raww)
 wt <- round(raww*if(k>=1)floor(k) else k)*hit
 curve <- cumsum(wt/sum(wt)-(!hit)/sum(!hit))
 edge <- hit & seq_along(hit)<=which.max(curve)
 stopifnot(identical(a$gene,rr$gene),identical(a$member,hit),err(a$score,curve)<1e-8,
           foc$NES[j]>0,identical(a$leading,edge),setequal(rr$gene[edge],strsplit(foc$lead[j],";")[[1]]))
}
d[,':='(org_member=gene %chin% groups[[1]],bind_member=gene %chin% groups[[2]])]
conflict <- d[org_member | bind_member][gene %in% d[(org_member|bind_member) & primary & !representative,gene]]
put(conflict[,.(gene,accession,group_id,n_parent,n_ddp,ratio,threshold_bh,primary,representative,single,org_member,bind_member)],"mapping_exceptions")
a <- d[representative & (org_member|bind_member)]
stopifnot(nrow(a)==.review_fixed[["n_union"]],sum(a$org_member & a$bind_member)==.review_fixed[["n_intersection"]])
stopifnot(all(a$org_edge==(a$gene %in% walk[pathway==cfg$focus[1]&leading,gene])),
          all(a$bind_edge==(a$gene %in% walk[pathway==cfg$focus[2]&leading,gene])))
# 4 | 各问题分列，时间项单独显示。没有给任何蛋白预留名额。
a[,':='(both_leading=org_edge & bind_edge,either_leading=org_edge|bind_edge,
    quality=primary & single & complete,
    peptides=n_agree>=2L & n_agree*2L>n_seq,
    rescale_ok=median_bh<.05 & unscaled_bh<.05 & sign(log2(median_ratio))==sign(effect) & sign(log2(unscaled_ratio))==sign(effect),
    omit_ok=complete & fifelse(effect>0,omit_min_ratio>cfg$fold,omit_max_ratio<1/cfg$fold),
    time_ok=time_bh<.05 & sign(log2(time_ratio))==sign(effect),
    direction=ifelse(effect>0,"higher","lower"))]
a[,before_time:=quality & peptides & rescale_ok & omit_ok]
a[,strict:=before_time & time_ok]
a[,old_either:=strict & either_leading]
a[,old_both:=strict & both_leading]
stopifnot(all(a$stable==a$strict),all(a$old_either==a$focus_any),all(a$old_both==a$focus_both),
          all(a$supported==(a$quality & a$peptides)),all(a$leave_ok==a$omit_ok))
orig <- fread(file.path(checkdir,"all_members.tsv"),encoding="UTF-8")
ii <- match(a$accession,orig$accession)
for(nm in c("gene","primary","before_time","org_member","bind_member","both_leading","either_leading","stable"))
 stopifnot(identical(a[[nm]],orig[[nm]][ii]))
keep <- c("gene","accession","ratio","low","high","threshold_bh","rank_p","rank_abs_effect","effect","direction","n_parent","n_ddp","primary","org_member","bind_member","org_edge","bind_edge","either_leading","both_leading","n_seq","n_agree","quality","peptides","supported","median_ratio","unscaled_ratio","median_bh","unscaled_bh","rescale_ok","omit_min_ratio","omit_max_ratio","omit_ok","before_time","time_ratio","time_bh","time_ok","strict","old_either","old_both","source_row")
a <- a[order(rank_p),..keep]
b <- a[primary==TRUE]
stopifnot(nrow(b)==.review_fixed[["n_topic"]],sum(b$both_leading)==.review_fixed[["n_topic_both_edges"]],sum(b$org_member & b$bind_member)==.review_fixed[["n_topic_both_terms"]],
          all(b$either_leading==(b$effect>0)),all(b$old_either==(b$strict & b$effect>0)))
tally <- function(x,label) data.table(stage=label,n=nrow(x),higher=sum(x$effect>0),lower=sum(x$effect<0))
stats <- rbind(tally(d[primary==TRUE],"all groups meeting TREAT"),
 tally(b,"two GO terms, primary"),tally(b[quality==TRUE],"complete and single"),
 tally(b[supported==TRUE],"also peptide support"),tally(b[supported & rescale_ok],"also other normalizations"),
 tally(b[before_time==TRUE],"also leave one out"),tally(b[strict==TRUE],"also time model"),
 tally(b[old_either==TRUE],"also either leading edge"),tally(b[old_both==TRUE],"also both leading edges"))
stopifnot(identical(stats$n,.review_fixed[["stage_counts"]]))
print(stats)
put(stats,"counts")
put(a,"topic_members")
put(b,"topic_hits")
put(b[,.(gene)],"genes")
# 5 | 图 A 用零效应原始 P 定位；上色仅按前面已经核对的 TREAT 判定。
# 对两个尾部都用 -log10 空间核对，避免极小 P 只通过宽松的绝对误差检查。
raw0 <- eb$p.value[,2]
rawT <- tr$p.value[,2]
stopifnot(all(is.finite(raw0) & raw0>0 & raw0<=1),
          err(-log10(raw0),-log10(d$zero_p))<1e-8,
          err(-log10(rawT),-log10(d$threshold_p))<1e-8,
          err(-log10(p.adjust(raw0,"BH")),-log10(d$zero_bh))<1e-8,
          err(-log10(qq),-log10(d$threshold_bh))<1e-8)
vt <- d[,.(gene,group_id,accession,source_row,primary,ratio,effect,zero_p,zero_bh,threshold_p,threshold_bh,
  within_margin=abs(effect)<=log2(cfg$fold),y_old=-log10(threshold_bh),y_new=-log10(zero_p),
  colour_group=fifelse(!primary,"other",fifelse(effect>0,"higher","lower")))]
stopifnot(nrow(vt)==.review_fixed[["n_tested"]], sum(vt$within_margin)==.review_fixed[["n_inside"]],
          uniqueN(vt[within_margin==TRUE,threshold_bh])==1L,
          vt[within_margin==TRUE,max(y_old)]<1e-9,
          vt[within_margin & primary,.N]==0L,vt[primary==FALSE,.N]==.review_fixed[["n_other"]])
put(vt,"volcano")
audit <- vt[,.(n=.N,different_y_old=uniqueN(y_old),different_y_new=uniqueN(y_new),
              threshold_p_min=min(threshold_p),threshold_p_max=max(threshold_p),
              threshold_bh_min=min(threshold_bh),threshold_bh_max=max(threshold_bh),
              old_y_min=min(y_old),old_y_max=max(y_old),new_y_min=min(y_new),new_y_max=max(y_new),
              n_selected=sum(primary)),by=within_margin]
print(audit)
put(audit,"panelA_check")
put(walk,"walk")
put(foc,"focus")
put(gettab("camera_all")[pathway %chin% cfg$focus],"camera")
put(gettab("ora_all")[pathway %chin% cfg$focus],"ora")
writeLines(capture.output(sessionInfo()),file.path(out,"R_session.txt"))
cat("PASS | Recomputed TREAT, ranking, 2 walks, member selection and all flags\n")

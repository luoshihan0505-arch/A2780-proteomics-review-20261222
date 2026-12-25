# 公开审阅副本。原脚本写死的项目值用 .review_fixed 占位，未附取值。校验条件保留，缺少私有输入时请仅阅读代码。
# 原分析在筛选完成后指定一个蛋白进行核查。这里保留指定步骤和后续分析，隐去两处标识。
# 只有 screen.lock.tsv 全部通过后才执行。查一位历史候选，绝不修改有效名单和判据。
sys.source(file.path(code,"sets.R"),envir=.GlobalEnv)
inputs <- readtab("input_manifest.tsv")
gmt <- inputs[role=="reference",path]
stopifnot(length(gmt)==3L,all(toupper(vapply(gmt,sha,""))==unlist(cfg$reference_sha)))
d <- readtab("decisions.tsv")
focus <- readtab("actin_candidates.tsv")
rr <- readtab("ranking.tsv")
samp <- readtab("samples.tsv")
ts <- readtab("all_models.tsv.gz")
tar <- .review_fixed[["target_accession"]]
target <- d[accession==tar]
stopifnot(nrow(target)==1L,identical(target$gene,.review_fixed[["target_symbol"]]))
put(target,"named_lookup.tsv")
put(readtab("peptides.tsv.gz")[accession==tar],"named_peptides.tsv")
put(ts[accession==tar],"named_models.tsv")
pgsub <- readtab("pg_values.tsv")[accession==tar]
scaled <- readtab("scaled_values.tsv")[accession==tar]
sample_columns <- samp$sample
val <- as.numeric(scaled[,..sample_columns])
raw_target <- as.numeric(pgsub[,..sample_columns])
samp[,':='(raw_pg=raw_target,scaled=val,log2=log2(val),
 relative=val/2^mean(log2(val[group=="A2780"]),na.rm=TRUE))]
put(samp,"named_samples.tsv")
# 若待核基因被移除，保持全背景其余 t 值不动；从排名和所有集合去除，重新限定大小并按三域共同校正。
second <- function(r,lab){
 setorder(r,-signed_t,gene)
 cs <- get_sets(gmt,r$gene)
 q <- enrich(r,cs)
 put(q,paste0("gsea_",lab,".tsv"))
 q[pathway %chin% cfg$focus,.(test=lab,genes=nrow(r),sets=nrow(q),pathway,NES,pval,bh,lead_n)]
}
leave_gene <- second(rr[gene!=target$gene],"omit_target")
# 附加诊断，不作为判定规则。用完整模型之外的时间项 t 值重排同样的代表。
tim <- ts[normalization=="time"]
rt <- copy(rr); rt[,signed_t:=tim$signed_t[match(accession,tim$accession)]]
adjusted <- second(rt,"time_adjusted")
put(rbind(leave_gene,adjusted),"set_diagnostics.tsv")
print(rbind(leave_gene,adjusted))
# 另一时间编码诊断：用等距序号替代文件头实际间隔，检查四模型入围差别，保留发生切换的行。
yy <- readtab("scaled_values.tsv")
mat <- log2(as.matrix(yy[match(d$accession,yy$accession),..sample_columns]))
rownames(mat) <- d$accession
ddp <- as.numeric(samp$group=="A2780_DDP")
altX <- model.matrix(~seq_along(ddp)+ddp)
eq <- treat(lmFit(mat,altX),lfc=log2(cfg$fold),trend=TRUE,robust=TRUE)
cmp <- d[,.(accession,gene,supported,effect,median_ratio,unscaled_ratio,median_bh,unscaled_bh,leave_ok,time_bh,stable)]
cmp[,':='(uniform_bh=p.adjust(eq$p.value[,3],"BH"),uniform_ratio=2^eq$coefficients[,3])]
cmp[,uniform_stable:=supported & leave_ok & median_bh<cfg$fdr & unscaled_bh<cfg$fdr &
    uniform_bh<cfg$fdr & sign(effect)==sign(log2(median_ratio)) &
    sign(effect)==sign(log2(unscaled_ratio)) & sign(effect)==sign(log2(uniform_ratio))]
put(cmp[uniform_stable!=stable],"time_changes.tsv")
put(cmp[,.(n=.N,timed=sum(stable),uniform=sum(uniform_stable),both=sum(stable & uniform_stable),
       timed_only=sum(stable & !uniform_stable),uniform_only=sum(!stable & uniform_stable))],"time_counts.tsv")
# 逐个画出富集曲线实际数值；用绝对统计量的权重，非成员每步负一除以非成员总数。
gs <- get_sets(gmt,rr$gene)
focused <- readtab("gsea_focus.tsv")
curves <- rbindlist(lapply(cfg$focus,function(n){
 isin <- rr$gene %in% gs[[n]]
 # fgsea 1.38 的 prepareStats 将全表绝对 t 放大并取整，曲线必须与统计检验共用相同精度。
 wt <- abs(rr$signed_t)
 factor_w <- 2^30/sum(wt)
 if(factor_w>=1) factor_w <- floor(factor_w)
 wt <- round(wt*factor_w)
 walk <- cumsum(ifelse(isin,wt/sum(wt[isin]),-1/sum(!isin)))
 trueES <- focused[pathway==n,ES]
 peak <- if(trueES>0)which.max(walk) else which.min(walk)
 stopifnot(abs(walk[peak]-trueES)<1e-8,abs(tail(walk,1))<1e-8)
 actual <- if(trueES>0)isin & seq_along(walk)<=peak else isin & seq_along(walk)>peak
 stopifnot(setequal(rr$gene[actual],strsplit(focused[pathway==n,lead],";",fixed=TRUE)[[1]]))
 data.table(pathway=n,pos=seq_along(walk),gene=rr$gene,t=rr$signed_t,score=walk,member=isin,leading=actual,peak=seq_along(walk)==peak)
}))
put(curves,"enrichment_walk.tsv")

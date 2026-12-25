# 为隐去结果数，文件名和字段名中含实际计数的部分已换成描述性名称。
# 解码之前只查指纹。结果计算和交叉核对分离；比较完整 ID 集，人数一致不够。
source("02_code/audit_20261222_1327/env.R",encoding="UTF-8")
readtab <- function(root,n)fread(file.path(root,n),encoding="UTF-8",na.strings="NA")
seal <- readtab(saved,"before_decode.tsv")
stopifnot(identical(sha(file.path(saved,seal$file)),seal$sha))
z <- readtab(saved,"coded_results.tsv")
lk <- readRDS(file.path(scratch,"lookup.rds"))
old <- file.path(prj$reading_root,"资料","independent_20261221")
now <- file.path(prj$reading_root,"资料","paper_screen_20261222_fig1A")
d <- readtab(old,"decisions.tsv")
m <- readtab(now,"topic_members.tsv"); b <- readtab(now,"topic_hits.tsv")
z[,original:=lk$original[match(accession,lk$pseudo)]]
exact <- function(left,right){
  length(left)>0L && !anyNA(left) && !anyNA(right) && !anyDuplicated(left) &&
    !anyDuplicated(right) && identical(sort(left),sort(right))
}
stopifnot(exact(d$accession,z$original))
z <- z[match(d$accession,original)]
dec <- function(k,left,right){
  data.table(test=k,old_n=length(left),coded_n=length(right),only_old=length(setdiff(left,right)),only_coded=length(setdiff(right,left)),identical_ids=exact(left,right))
}
keys <- c("primary","representative","supported","stable","any_edge","focus_any","focus_both")
tests <- rbindlist(lapply(keys,function(n)dec(n,d$accession[d[[n]]],z$original[z[[n]]])))
tests <- rbind(tests,dec("union",m$accession,z[member==TRUE,original]),
  dec("topic",b$accession,z[topic==TRUE,original]),
  dec("strict",b[strict==TRUE,accession],z[strict==TRUE,original]),
  dec("topic_higher",b[effect>0,accession],z[topic & effect>0,original]),
  dec("topic_lower",b[effect<0,accession],z[topic & effect<0,original]))
dump_table(tests,"selection_check.tsv");print(tests)
standard <- c("primary","single","complete","n_parent","n_ddp","representative","n_seq","n_agree","supported","alt_ok","leave_ok","stable","all_sig_edges","any_edge","org_edge","bind_edge","focus_any","focus_both","first_stop","rank_p","rank_abs_effect")
errs <- rbindlist(lapply(standard,function(n)data.table(field=n,units="disagreeing_rows",error=sum(is.na(d[[n]])!=is.na(z[[n]]) | (!is.na(d[[n]]) & d[[n]]!=z[[n]])))))
for(n in c("effect","ratio","signed_t","time_bh","median_bh","unscaled_bh","low","high","threshold_bh","threshold_p","zero_bh","zero_p","time_ratio","median_ratio","unscaled_ratio","omit_min_ratio","omit_max_ratio")){
  a <- d[[n]]; a2 <- z[[n]]
  stopifnot(identical(is.na(a),is.na(a2)))
  absolute <- n %in% c("effect","signed_t")
  stopifnot(n %in% names(d),n %in% names(z),length(a)>0,any(!is.na(a)))
  if(!absolute){a <- log2(a);a2 <- log2(a2)}
  errs <- rbind(errs,data.table(field=n,units=if(absolute)"absolute_difference" else "log2_difference",error=max(abs(a-a2),na.rm=TRUE)))
}
dump_table(errs,"field_checks.tsv");print(errs[error!=0])
tr <- data.table(source_row=d$source_row,shuffled_row=z$source_row,accession=d$accession,pseudo_id=z$accession,gene=d$gene,ratio_original=d$ratio,ratio_masked=z$ratio,rank_original=d$rank_p,rank_masked=z$rank_p,primary_original=d$primary,primary_masked=z$primary,topic_original=d$accession%chin%b$accession,topic_masked=z$topic,strict_original=d$accession%chin%b[strict==TRUE,accession],strict_masked=z$strict)
dump_table(tr,"trace_all.tsv")
dump_table(tr[topic_original|topic_masked],"trace_topic.tsv")
a <- readtab(old,"gsea_all.tsv"); b2 <- readtab(saved,"coded_sets.tsv")
stopifnot(exact(a$pathway,b2$pathway)); b2 <- b2[match(a$pathway,pathway)]
cat("Set level decisions differ:",sum((a$bh<.05)!=(b2$bh<.05)), " max |NES delta|",max(abs(a$NES-b2$NES)),"\n")
stopifnot(all(tests$identical_ids),all(errs$error<1e-7))
# 前缘是否在主差异层带来独立的区分？在更宽的背景中检验同一说法是否仍成立。
layer <- function(x,id) x[,.(layer=id,n=.N,higher=sum(effect>0),lower=sum(effect<0),
  org_disagree=sum(org_edge!=(org_member&effect>0)),bind_disagree=sum(bind_edge!=(bind_member&effect>0)),
  both_annotated=sum(org_member & bind_member),both_annotated_plus=sum(org_member&bind_member&effect>0),
  both_annotated_minus=sum(org_member&bind_member&effect<0),both_edge=sum(org_edge&bind_edge))]
comp <- rbind(layer(m,"all"),layer(b,"main"),layer(b[strict==TRUE],"strict"))
dump_table(comp,"edge_comparison.tsv");print(comp)
# 统计文献检索口径。检索项可以重复，绝不把非零命中当作因果证据。
r <- readtab(now,"queries.tsv");r[,alias_in_query:=grepl(" OR ",sub(" AND .*","",query),fixed=TRUE)]
print(r[,.(queries=.N,total=sum(hits),saved=sum(captured),truncated=sum(hits>captured),with_alias=sum(alias_in_query)),by=theme])
dump_table(r[,.(gene,theme,hits,captured,alias_in_query,incomplete=hits>captured)],"search_scope.tsv")

# 合并相互独立构造的全背景排名和逐蛋白证据。没有输入候选姓名或固定名额。
d[,supported:=primary & complete & single & n_agree>=2L & 2L*n_agree>n_seq]
d[,stable:=supported & alt_ok & leave_ok]
signif_sets <- gsea[!is.na(bh) & bh<cfg$fdr]
leads <- data.table(pathway=rep(signif_sets$pathway,signif_sets$lead_n),gene=unlist(strsplit(signif_sets$lead,";",fixed=TRUE),use.names=FALSE))
leads[,NES:=signif_sets$NES[match(pathway,signif_sets$pathway)]]
leads[,accession:=repdata$accession[match(gene,repdata$gene)]]
leads[,consistent:=sign(NES)==sign(d$effect[match(accession,d$accession)])]
stopifnot(!anyNA(leads$accession),!anyDuplicated(leads[,.(pathway,gene)]))
put(leads,"significant_leading_edges.tsv.gz")
freq <- leads[consistent==TRUE,.N,by=accession]
d[,all_sig_edges:=0L];d[freq,on="accession",all_sig_edges:=i.N]
d[,':='(org_edge=accession %chin% leads[consistent & pathway==cfg$focus[1],accession],
          bind_edge=accession %chin% leads[consistent & pathway==cfg$focus[2],accession])]
d[,any_edge:=stable & all_sig_edges>0]
d[,focus_any:=stable & (org_edge | bind_edge)]
d[,focus_both:=stable & org_edge & bind_edge]
d[,first_stop:=fcase(!primary,"TREAT",!complete,"incomplete",!single,"multiple_accessions",
  !supported,"peptide_support",!alt_ok,"other_model",!leave_ok,"omission",
  !representative,"no_unique_representative",!any_edge,"no_concordant_GO_edge",
  !focus_any,"outside_actin_focus",default="retained_in_focus")]
setorder(d,threshold_p,accession)
results <- d[,.(gene,accession,group_id,n_parent,n_ddp,ratio,low,high,effect,signed_t,rank_p,rank_abs_effect,
   threshold_p,threshold_bh,zero_p,zero_bh,primary,single,complete,representative,n_seq,n_agree,supported,
   median_ratio,unscaled_ratio,time_ratio,median_bh,unscaled_bh,time_bh,alt_ok,
   omit_min_ratio,omit_max_ratio,leave_ok,stable,all_sig_edges,any_edge,org_edge,bind_edge,focus_any,focus_both,first_stop,source_row)]
put(results,"decisions.tsv")
put(results[stable==TRUE],"stable.tsv")
put(results[any_edge==TRUE],"all_GO_candidates.tsv")
put(results[focus_any==TRUE],"actin_candidates.tsv")
a <- c(vendor=nrow(pg),tested=nrow(d),treat=sum(d$primary),complete_single=sum(d$primary & d$complete & d$single),
    supported=sum(d$supported),alternate=sum(d$supported & d$alt_ok),stable=sum(d$stable),
    represented=sum(d$stable & d$representative),any_GO=sum(d$any_edge),
    either_actin=sum(d$focus_any),both_flag=sum(d$focus_both))
stopifnot(all(diff(a)<=0),all(!d$focus_any | d$any_edge),all(!d$focus_both | d$focus_any))
put(data.table(step=names(a),n=unname(a)),"flow.tsv")
print(a)

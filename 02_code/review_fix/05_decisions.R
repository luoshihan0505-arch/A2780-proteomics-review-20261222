# 在读取任何专题前完成全表。严格层是附加一致性标记，无特定方向要求。
finish_global <- function(d,xref,repdata,enrich,cfg,put){
 d <- copy(d)
 d[,supported:=primary & complete & single & n_agree>=2L & 2L*n_agree>n_seq]
 d[,stable:=supported & alt_ok & leave_ok]
 d[,direction:=fcase(effect>0,'higher',effect<0,'lower',default='unchanged')]
 d[,first_stop:=fcase(!primary,"TREAT",!complete,"incomplete",!single,"multiple_accessions",
    !supported,"peptide_support",!alt_ok,"other_model",!leave_ok,"omission",default="passed")]
 sig <- enrich$gsea[is.finite(bh) & bh<cfg$fdr & lead_n>0L & is.finite(NES)]
 edges <- data.table(pathway=rep(sig$pathway,sig$lead_n),
  gene=as.character(unlist(strsplit(sig$lead,';',fixed=TRUE),use.names=FALSE)),NES=rep(sig$NES,sig$lead_n))
 edges[,accession:=repdata$accession[match(gene,repdata$gene)]]
 edges[,consistent:=sign(NES)==sign(d$effect[match(accession,d$accession)])]
 stopifnot(!anyNA(edges$accession),!anyDuplicated(edges[,.(pathway,gene)]))
 put(edges,"significant_leading_edges.tsv.gz")
 freq <- edges[consistent==TRUE,.N,by=accession]
 d[,all_sig_edges:=0L]
 d[freq,on="accession",all_sig_edges:=i.N]
 d[,any_edge:=stable & all_sig_edges>0L]
 setorder(d,threshold_p,accession)
 put(d,'decisions.tsv');put(d[stable==TRUE],'stable.tsv');put(d[any_edge==TRUE],'all_GO_candidates.tsv')
 # 未检验的 P、调整值和主命中标记保留 NA。行号自公司表标题的下一行开始。
 rows <- xref[,.(source_row,group_id,accession,gene,exclude,n_parent,n_ddp,pattern,reason)]
 i <- match(rows$accession,d$accession)
 rows[,':='(primary=d$primary[i],threshold_p=d$threshold_p[i],threshold_bh=d$threshold_bh[i],
            in_ranking=accession %chin% repdata$accession)]
 rows[,state:=fcase(is.na(primary),'not_tested',primary,'passed',default='tested_not_passed')]
 stopifnot(!anyDuplicated(rows$source_row),identical(rows$source_row,seq_len(nrow(rows))+1L),
    all(is.na(rows$primary)==(rows$reason!='tested')),sum(!is.na(i))==nrow(d),
    !any(rows$in_ranking & is.na(rows$primary)))
 put(rows,'row_accounting.tsv')
 put(rows[state=='not_tested'],'not_tested.tsv')
 put(rows[,.N,by=.(n_parent,n_ddp,reason,state)][order(n_parent,n_ddp,reason,state)],'detection_summary.tsv')
 d
}

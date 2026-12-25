# 专题只能读已经完成的全库结果，不参与模型、集合过滤、种子和 BH。
choose_topic <- function(choice,library,cfg){
 eligible <- names(library$sets)
 ids <- switch(choice,original=yaml::read_yaml(file.path(source_dir,'inputs.yml'))$focus,
  alternate=head(sort(eligible,method="radix"),2),empty=character(),stop('Unknown topic request'))
 reason <- switch(choice,original='肌动蛋白参与细胞力学的既有问题，依据 2026-12-21 方案第5条回顾性查看。首次选择时间未知。',
  alternate='按合格集合 ID 字典序取前两项，仅检查不变性。',empty='空专题仅检查不变性。')
 list(ids=ids,reason=reason,version=if(choice=='original')'2026-12-21 section 5' else 'acceptance-3',
  when=if(choice=='original')'unknown' else 'test_only')
}
# 复现 fgsea 标准加权。负峰取最小值，负向前缘由谷底之后的成员构成。
walk_one <- function(rr,term,members,row){
 hit <- rr$gene %chin% members
 wt <- abs(rr$signed_t)
 scale <- 2^30/sum(wt)
 if(scale>=1)scale <- floor(scale)
 wt <- round(wt*scale)
 if(!any(hit)||all(hit)||!is.finite(row$ES)) return(NULL)
 gain <- if(sum(wt[hit])>0) wt/sum(wt[hit]) else rep(1/sum(hit),length(hit))
 walk <- cumsum(ifelse(hit,gain,-1/sum(!hit)))
 pos <- seq_along(walk)
 if(row$ES==0)return(NULL)
 # 并列谷值、零权重时按 fgsea 的成员前后极值定界。另由全长累积曲线核对符号、峰值和终点。
 z <- fgsea::calcGseaStat(wt,which(hit),returnLeadingEdge=TRUE)
 stopifnot(length(z$leadingEdge)>0L,abs(z$res-row$ES)<1e-8)
 peak <- if(row$ES>0)max(z$leadingEdge) else min(z$leadingEdge)-1L
 lead <- pos %in% z$leadingEdge
 extreme <- if(row$ES>0)max(walk) else min(walk)
 stopifnot(peak>=1L,peak<=length(walk),abs(extreme-row$ES)<1e-8,
           abs(walk[peak]-row$ES)<1e-8,abs(tail(walk,1))<1e-8,
           setequal(rr$gene[lead],strsplit(row$lead,';',fixed=TRUE)[[1]]))
 data.table(pathway=term,pos=pos,gene=rr$gene,t=rr$signed_t,score=walk,
  member=hit,leading=lead,peak=pos==peak)
}
topic_analysis <- function(d,rr,library,meta,cfg,put){
 ids <- as.character(meta$ids)
 stopifnot(!anyNA(ids),!anyDuplicated(ids),all(nzchar(ids)),!anyDuplicated(rr$gene),
           !anyDuplicated(d$accession),setequal(rr$accession,d[representative==TRUE,accession]))
 go <- copy(library$gsea)
 setorder(go,bh,pval,pathway,na.last=TRUE)
 go[,full_rank:=.I]
 f <- data.table(pathway=ids)
 idx <- match(ids,go$pathway)
 n <- vapply(ids,function(s)length(intersect(rr$gene,library$catalog[[s]])),0L)
 f[,':='(size=unname(n),full_rank=go$full_rank[idx],NES=go$NES[idx],ES=go$ES[idx],
   pval=go$pval[idx],bh=go$bh[idx],reason=rep(meta$reason,.N),chosen=rep(meta$when,.N),
   protocol=rep(meta$version,.N),purpose=rep('exploratory',.N))]
 f[,status:=fcase(!pathway %chin% names(library$catalog),'not_in_catalog',
    !pathway %chin% names(library$sets),'outside_size',!is.finite(bh)|!is.finite(NES)|!is.finite(ES)|ES==0,'not_estimable',default='tested')]
 f[,significant:=fifelse(is.finite(bh),bh<cfg$fdr,NA)]
 put(f,'focus.tsv')
 curves <- data.table(pathway=character(),pos=integer(),gene=character(),t=numeric(),
    score=numeric(),member=logical(),leading=logical(),peak=logical())
 membership <- data.table(pathway=character(),gene=character(),leading=logical(),significant_aligned=logical())
 for(i in seq_len(nrow(f))){
  term <- f$pathway[i]
  if(!term %chin% names(library$catalog))next
  g <- intersect(rr$gene,library$catalog[[term]])
  w <- if(f$status[i]=='tested')walk_one(rr,term,g,go[idx[i]]) else NULL
  if(!is.null(w)) curves <- rbind(curves,w)
  islead <- if(is.null(w))rep(NA,length(g)) else w$leading[match(g,w$gene)]
  aligned <- if(is.null(w))rep(NA,length(g)) else islead & f$significant[i] & sign(rr$effect[match(g,rr$gene)])==sign(f$NES[i])
  membership <- rbind(membership,data.table(pathway=rep(term,length(g)),gene=g,leading=islead,significant_aligned=aligned))
 }
 put(curves,'walk.tsv'); put(membership,'topic_membership.tsv')
 # 集合成员资格来自目录。未通过全库规模限制时仍可列成员，但无该集合富集统计或前缘。
 m <- copy(d[representative & gene %chin% membership$gene])
 flags <- membership[,.(either_leading=any(leading),significant_aligned=any(significant_aligned)),by=gene]
 m[,':='(either_leading=flags$either_leading[match(gene,flags$gene)],
   significant_aligned=flags$significant_aligned[match(gene,flags$gene)])]
 m[,':='(strict=primary & stable,old_reconstructed=stable & significant_aligned,
    bh_scope=rep('all_tested_protein_groups',.N))]
 hits <- m[primary==TRUE]
 stopifnot(!anyDuplicated(hits$gene),!anyDuplicated(hits$accession),!anyNA(hits$strict))
 put(m,'topic_members.tsv');put(hits,'topic_hits.tsv');put(hits[strict==TRUE],'topic_strict.tsv')
 put(m[old_reconstructed==TRUE],'legacy_reconstructed.tsv')
 put(data.table(requested=length(ids),evaluated=sum(f$status=='tested'),significant_global=sum(go$bh<cfg$fdr,na.rm=TRUE),
    members=nrow(m),hits=nrow(hits),higher=sum(hits$effect>0),lower=sum(hits$effect<0),
    strict=sum(hits$strict),topic_status=if(!length(ids))'empty_request' else if(!any(f$status=='tested'))'no_estimable_set' else 'ready',
    direction_status=if(!nrow(hits))'no_hits' else if(all(hits$effect>0))'higher_only' else if(all(hits$effect<0))'lower_only' else 'two_directions'),
    'topic_status.tsv')
 list(hits=hits,focus=f,walk=curves,members=m)
}

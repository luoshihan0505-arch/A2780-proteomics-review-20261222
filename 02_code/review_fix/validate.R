# 独立按有序 p*m/rank 并做反向累计最小值，NA 保留，总检验数含不可估计者。
manual_bh <- function(p){
 ans <- rep(NA_real_,length(p))
 stopifnot(all(is.na(p)|(is.finite(p)&p>=0&p<=1)))
 k <- order(p,na.last=NA)
 if(length(k))ans[k] <- pmin(1,rev(cummin(rev(p[k]*length(p)/seq_along(k)))))
 ans
}
errors <- function(x,y){
 stopifnot(length(x)==length(y),identical(is.na(as.vector(x)),is.na(as.vector(y))))
 if(!is.numeric(x)&&!is.numeric(y)){stopifnot(all(as.character(x)==as.character(y),na.rm=TRUE));return(0)}
 stopifnot(all(is.na(x)|is.finite(x)),all(is.na(y)|is.finite(y)))
 max(0,abs(x-y),na.rm=TRUE)
}
audit_bh <- function(src,d,hits,library,cfg,put){
 go <- read_t(file.path(src,'gsea_all.tsv'));ora <- read_t(file.path(src,'ora_all.tsv'));cam <- read_t(file.path(src,'camera_all.tsv'))
 one <- function(f,p,q,bg,scope,what,file){
   e <- errors(manual_bh(p),q)
   data.table(family=f,hypothesis=what,background=bg,scope=scope,tests=length(p),
    missing=sum(is.na(p)),BH_below_threshold=sum(q<cfg$fdr,na.rm=TRUE),threshold=cfg$fdr,
    max_abs_error=e,passed=e<=tol,file=file,missing_rule='NA retained in family denominator')
 }
 tests <- rbind(
   one('TREAT',d$threshold_p,d$threshold_bh,nrow(d),'all tested protein groups','abs(log2FC) <= log2(fold)','decisions.tsv'),
   one('zero',d$zero_p,d$zero_bh,nrow(d),'all tested protein groups','log2FC = 0','decisions.tsv'),
   one('GSEA',go$pval,go$bh,sum(d$representative),'BP + MF + CC','no enrichment across the signed moderated-t ranking','gsea_all.tsv'),
   one('ORA',ora$p,ora$bh,library$n_background,'BP + MF + CC x both directions','no over-representation among annotated representatives','ora_all.tsv'),
   one('CAMERA',cam$PValue,cam$bh,library$n_complete,'BP + MF + CC, complete representatives','no competitive difference vs complement, correlation 0.01','camera_all.tsv'))
 put(tests,'bh_check.tsv')
 stopifnot(all(tests$passed),!anyDuplicated(d$accession),!anyDuplicated(hits$accession))
 idx <- match(hits$accession,d$accession);stopifnot(!anyNA(idx))
 deltas <- rbindlist(lapply(c('threshold_p','threshold_bh','zero_p','zero_bh'),function(f){
  data.table(field=f,n=nrow(hits),max_abs_error=errors(hits[[f]],d[[f]][idx]),scope='copied_from_full_family')
 }))
 put(deltas,'subset_p_check.tsv')
 stopifnot(all(deltas$max_abs_error<=tol))
}
# 逐个字段、按 ID 对齐，基因另查原始排序次序。缺失位置不许改变。
compare_globals <- function(reference,other,tag){
 keys <- list(decisions='accession',ranking='gene',gsea_all='pathway',ora_all=c('pathway','side'),
              camera_all='pathway',set_inventory='pathway',row_accounting='source_row')
 rbindlist(lapply(names(keys),function(f){
  x <- read_t(file.path(reference,paste0(f,'.tsv'))); y <- read_t(file.path(other,paste0(f,'.tsv')))
  key <- keys[[f]]
  stopifnot(identical(names(x),names(y)),!anyDuplicated(x[,..key]),!anyDuplicated(y[,..key]),nrow(x)==nrow(y))
  if(f=='ranking')stopifnot(identical(x$gene,y$gene))
  setorderv(x,key);setorderv(y,key)
  rbindlist(lapply(names(x),function(k){
    err <- errors(x[[k]],y[[k]])
    data.table(test=tag,table=f,join_key=paste(key,collapse='+'),field=k,n=nrow(x),max_abs_error=err,tolerance=tol,passed=err<=tol)
  }))
 }))
}
count_steps <- function(rows,d,t,library,cfg,put){
 count <- function(n,z,unit='protein_group'){
  data.table(step=n,unit=unit,total=nrow(z),higher=sum(z$effect>0),lower=sum(z$effect<0),unchanged=sum(z$effect==0))
 }
 val <- function(n,k,unit) data.table(step=n,unit=unit,total=k,higher=NA_integer_,lower=NA_integer_,unchanged=NA_integer_)
 out <- rbind(val('input',nrow(rows),'protein_group'),val('not_tested',sum(is.na(rows$primary)),'protein_group'),
  count('tested',d),count('representative',d[representative==TRUE],'gene'),
  count('primary',d[primary==TRUE]),count('stable',d[stable==TRUE]),
  count('members',t$members,'representative_gene'),count('topic_hits',t$hits,'representative_gene'),
  count('strict',t$hits[strict==TRUE],'representative_gene'),
  count('legacy_reconstructed',t$members[old_reconstructed==TRUE],'representative_gene'),
  val('GSEA_tested',nrow(library$gsea),'set'),val('GSEA_significant',sum(library$gsea$bh<cfg$fdr,na.rm=TRUE),'set'))
 put(out,'counts.tsv')
}

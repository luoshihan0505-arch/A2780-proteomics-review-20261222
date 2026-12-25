# 正式分析锁定后独立运行。按每项实际依赖加载历史表，不使用隐藏常量补人数。
history <- function(base,d,t,go,put,hdir,oldfig,oldfig_manifest){
 files <- data.table(file=character(),sha256=character())
 load_checked <- function(parent,fn,seal){
   if(length(fn)!=1L || !file.exists(seal)||!file.exists(file.path(parent,fn)))return(NULL)
   ref <- read_t(seal);stopifnot(!anyDuplicated(ref$file))
   i <- match(fn,ref$file)
   if(is.na(i))return(NULL)
   path <- file.path(parent,fn)
   digest0 <- hash(path)
   stopifnot(digest0==toupper(ref$sha256[i]))
   files <<- rbind(files,data.table(file=path,sha256=digest0))
   x <- read_t(path)
   if('accession'%in%names(x))stopifnot(!anyDuplicated(x$accession))
   if('pathway'%in%names(x))stopifnot(!anyDuplicated(x$pathway))
   x
 }
 seal <- file.path(hdir,'screen.lock.tsv')
 old <- load_checked(hdir,'actin_candidates.tsv',seal)
 hist_d <- load_checked(hdir,'decisions.tsv',seal)
 oldgo <- load_checked(hdir,'gsea_all.tsv',seal)
 panel <- list.files(oldfig,pattern='^both[0-9]+[.]tsv$')
 bid <- load_checked(oldfig,panel,oldfig_manifest)
 inputs <- list(old=old,hist_d=hist_d,oldgo=oldgo,bid=bid)
 put(files,'historical_files.tsv')
 if(!is.null(old)){
 all_ids <- unique(c(old$accession,bid$accession,t$accession))
 v <- data.table(accession=all_ids,old_list=all_ids%in%old$accession,previous_panel=if(is.null(bid))rep(NA,length(all_ids)) else all_ids%in%bid$accession,new_list=all_ids%in%t$accession)
 a <- match(v$accession,d$accession); j <- match(v$accession,t$accession)
 v[,':='(gene=d$gene[a],source_row=d$source_row[a],direction=d$direction[a],strict=t$strict[j],
   leading=t$either_leading[j],significant_aligned=t$significant_aligned[j],first_check=d$first_stop[a])]
 v[,change:=fcase(old_list & new_list,'retained',old_list & !new_list,'removed',!old_list & new_list,'added',default='historical_panel_only')]
 v[,reason:=fcase(change=='retained','passed_both_definitions',!new_list,'outside_current_member_primary_intersection',
              !strict & !significant_aligned,'additional_check_and_edge',!strict,'additional_check',
              !significant_aligned,'no_significant_aligned_edge',default='other_change_review')]
 setorder(v,change,accession)
 put(v,'list_comparison.tsv')
 put(v[change!='retained'],'list_changes.tsv')
 put(v[,.N,by=.(change,direction,strict,reason)][order(change,direction,strict)],'list_change_summary.tsv')

 }
 H <- read_t(file.path(base,'topic','legacy_reconstructed.tsv'))
 F <- read_t(file.path(base,'topic','focus.tsv'))
 A <- if(!is.null(oldgo))oldgo[match(F$pathway,pathway)]
 same <- function(x,y)length(x)==length(y)&&!anyDuplicated(x)&&!anyDuplicated(y)&&setequal(x,y)
 # 旧检查项只在这里判断是否重现；不同就记录差异，不回滚新结果。
 r <- list()
 add <- function(k,ok,detail=''){
   required <- if(k=='stage counts from full old tables')c('hist_d','old','bid') else if(startsWith(k,'old definition'))'old' else if(grepl('previous panel|equivalence',k))'bid' else if(grepl('GSEA|NES|focus',k))'oldgo' else 'hist_d'
   absent <- required[vapply(required,function(n)is.null(inputs[[n]]),logical(1))]
   if(length(absent)){
     r[[k]] <<- data.table(check=k,status='未执行',reason=paste('缺失历史文件或清单',paste(absent,collapse=', ')))
   }else{
     r[[k]] <<- data.table(check=k,status=if(isTRUE(ok))'通过' else '失败',reason=detail)
   }
 }
 add('old definition vs original IDs',same(old$accession,H$accession))
 add('bidirectional vs previous panel',same(bid$accession,t$accession))
 add('strict vs previous panel',same(bid[strict==TRUE,accession],t[strict==TRUE,accession]))
 add('primary IDs',same(hist_d[primary==TRUE,accession],d[primary==TRUE,accession]))
 add('tested IDs',same(hist_d$accession,d$accession))
 add('ranked representative IDs',same(hist_d[representative==TRUE,accession],d[representative==TRUE,accession]))
 add('historical positive NES',isTRUE(nrow(F)>0L&&all(F$NES>0)),'旧复核的正向要求，仅作历史比较')
 add('historical focus significance',isTRUE(nrow(F)>0L&&all(F$bh<.05)),'旧复核的显著性要求，仅作历史比较')
 add('historical positive-effect and edge equivalence',identical(t$significant_aligned,t$effect>0),'历史图代码的正向关系，仅作历史比较')
 add('focus vs historical NES sign and BH flag',all(sign(F$NES)==sign(A$NES)&(F$bh<.05)==(A$bh<.05)))
 add('stage counts from full old tables',identical(c(nrow(d),sum(d$primary),sum(d$supported),sum(d$stable),nrow(t),sum(t$strict),nrow(H)),
      c(nrow(hist_d),sum(hist_d$primary),sum(hist_d$supported),sum(hist_d$stable),nrow(bid),sum(bid$strict),nrow(old))))
 for(field in c('effect','threshold_p','threshold_bh','zero_p','zero_bh')){
   if(is.null(hist_d)){add(paste('historical protein',field),FALSE);next}
   err <- tryCatch(errors(d[[field]],hist_d[[field]][match(d$accession,hist_d$accession)]),error=function(e)Inf)
   add(paste('historical protein',field),is.finite(err)&&err<=tol,format(err,digits=6))
 }
 for(field in c('NES','pval','bh')){
   if(is.null(oldgo)){add(paste('historical GSEA',field),FALSE);next}
   err <- tryCatch(errors(go[[field]],oldgo[[field]][match(go$pathway,oldgo$pathway)]),error=function(e)Inf)
   add(paste('historical GSEA',field),is.finite(err)&&err<=tol,format(err,digits=6))
 }
 z <- rbindlist(r)
 put(z,'regression.tsv')
 print(z)
 invisible(z)
}

# 只读处理已锁定的分析输出。单独比对合成和真实。规定容差见 common.R，历史回归相互隔离。
source('02_code/review_fix/common.R',encoding='UTF-8')
source(file.path(code,'tests/history.R'),encoding='UTF-8')
args <- commandArgs(TRUE)
stopifnot(length(args)==5L,all(grepl('^[A-Za-z][A-Za-z0-9_]*$',args)))
dirs <- file.path(result_dir,args)
base <- dirs[1];root <- new_dir(dirs[5]);put <- writer(root)
log_setup(root)
for(path in dirs[1:4])check_lock(path,'output.lock.tsv')
glob <- file.path(dirs[1:3],'global')
access <- function(n)read_t(file.path(base,n))
d <- access('global/decisions.tsv')
r <- access('global/ranking.tsv')
f <- access('topic/focus.tsv')
t <- access('topic/topic_hits.tsv')
go <- access('global/gsea_all.tsv')
cfg <- base_config()
sc <- read_t(file.path(dirs[4],'parameters.tsv'))
stopifnot(all(vapply(names(sc),function(k)isTRUE(all.equal(sc[[k]],cfg[[k]])),logical(1))))
# 原、替换、空专题为三个全新会话。检查输入指纹、参数和生产脚本相同。
for (p in dirs[1:3]){
 for(n in c('input_manifest.tsv','parameters.tsv'))stopifnot(hash(file.path(p,'global',n))==hash(file.path(base,'global',n)))
 sig <- read_t(file.path(p,'code_at_start.tsv'))
 prod <- sig
 stopifnot(all(hash(prod$file)==prod$sha256))
}
qa <- rbind(compare_globals(glob[1],glob[2],'alternate'),compare_globals(glob[1],glob[3],'empty'))
put(qa,'invariance.tsv')
put(qa[,.(fields=.N,rows=unique(n),worst=max(max_abs_error),pass=all(passed)),by=.(test,table)],'invariance_summary.tsv')
stopifnot(all(qa$passed),!nrow(read_t(file.path(dirs[3],'topic/focus.tsv'))),
        !setequal(f$pathway,read_t(file.path(dirs[2],'topic/focus.tsv'))$pathway))
m <- access('global/row_accounting.tsv')
inputs <- access('global/input_manifest.tsv')
file <- inputs[role=='vendor'&endsWith(path,'report.pg_matrix.tsv'),path]
p <- read_t(file)
s <- access('design/design_samples.tsv')
x <- as.matrix(p[,s$instrument,with=FALSE])
x[x<=0|!is.finite(x)] <- NA_real_
n1 <- rowSums(is.finite(x[,s$group=='A2780',drop=FALSE]))
n2 <- rowSums(is.finite(x[,s$group=='A2780_DDP',drop=FALSE]))
flag <- grepl('(^|;)(REV_|CON_|DECOY_|CONTAMINANT|REVERSE)',p$Protein.Group,ignore.case=TRUE)
tested <- n1>=cfg$minimum & n2>=cfg$minimum & !flag
stopifnot(identical(m$group_id,p$Protein.Group),identical(m$source_row,seq_len(nrow(p))+1L),
 all(n1==m$n_parent),all(n2==m$n_ddp),all(flag==m$exclude),
 identical(tested,m$state!='not_tested'),all(is.na(m$threshold_p)==!tested),
 setequal(d$source_row,m$source_row[tested]),setequal(r$accession,m$accession[m$in_ranking]),
 !any(m$in_ranking[!tested]),all(d$primary==(d$threshold_bh<cfg$fdr)))
put(m[,.(protein_groups=.N,tested=sum(state!='not_tested'),primary=sum(primary,na.rm=TRUE),ranked=sum(in_ranking)),by=.(n_parent,n_ddp)][order(n_parent,n_ddp)],'detection.tsv')
# 以三份原库中的确切成员直接核验双向专题，不以画图表为真值。
gmt <- inputs[role=='reference',path]
members <- unique(unlist(lapply(gmt,function(fpath){
 q <- strsplit(readLines(fpath,warn=FALSE),'\t',fixed=TRUE)
 unlist(lapply(q,function(fields)if(fields[1]%in%f$pathway)fields[-(1:2)]),use.names=FALSE)
}),use.names=FALSE))
rebuild <- d[representative & primary & gene %chin% members]
stopifnot(setequal(rebuild$accession,t$accession),!anyDuplicated(t$accession),
  setequal(t[strict==TRUE,accession],rebuild[complete & single & n_agree>=2 & 2*n_agree>n_seq & alt_ok & leave_ok,accession]))
cpts <- access('figures/panel_c.tsv')
v <- access('figures/volcano.tsv')
svg <- access('figures/svg_points.tsv')
verify_points <- function(x,expected,pat,label){
 a <- svg[grepl(pat,svg)]
 stopifnot(!anyDuplicated(a$accession),!anyDuplicated(x$accession),setequal(x$accession,expected$accession),setequal(a$accession,x$accession))
 ii <- match(a$accession,expected$accession)
 if(label=='C'){
  stopifnot(all((toupper(a$fill)!='#FFFFFF')==expected$strict[ii]))
 }else{
  stopifnot(all((toupper(a$fill)!='#808080')==expected$primary[ii]))
  pts <- v[match(d$accession,accession)]
  stopifnot(identical(pts$primary,d$primary),all(pts$primary==(pts$threshold_bh<cfg$fdr)),
     errors(d$threshold_bh,pts$threshold_bh)<=tol,errors(pts$y_new[!pts$p_underflow],-log10(d$zero_p[!pts$p_underflow]))<=tol)
 }
 data.table(panel=label,source=nrow(expected),plotted=nrow(x),svg=nrow(a),IDs=TRUE,fill=TRUE)
}
put(rbind(verify_points(v,d,'Figure1A','A'),verify_points(cpts,t,'Figure1C','C')),'rendered.tsv')
for(path in dirs[1:3]){
 stopifnot(all(read_t(file.path(path,'bh_check.tsv'))$passed),
  all(read_t(file.path(path,'subset_p_check.tsv'))$max_abs_error<=tol))
}
ss <- dirs[4]
stopifnot(all(read_t(file.path(ss,'tests.tsv'))$status=='通过'),all(read_t(file.path(ss,'graphics','figure_tests.tsv'))$id_match),
         all(read_t(file.path(ss,'units','design_tests.tsv'))$result=='通过'))
# 各方向和不显著结果同时保存，不从多方法中事后挑选。
cam <- access('global/camera_all.tsv');ora <- access('global/ora_all.tsv')
focus_family <- f[,.(pathway,full_rank,ES,NES,gsea_p=pval,gsea_bh=bh)]
focus_family[,camera_bh:=cam$bh[match(pathway,cam$pathway)]]
for(dir in c("higher","lower")){
  part <- ora[side==dir]
  focus_family[,(paste0('ora_',dir,'_bh')):=part$bh[match(pathway,part$pathway)]]
}
put(focus_family,'topic_methods.tsv')
summ <- function(n,dir,q) data.table(family=n,tests=length(q),passed=sum(q<cfg$fdr,na.rm=TRUE),
    positive=sum(q<cfg$fdr & dir==1,na.rm=TRUE),negative=sum(q<cfg$fdr & dir==-1,na.rm=TRUE),
    unavailable=sum(is.na(q)))
put(rbind(summ('TREAT',sign(d$effect),d$threshold_bh),summ('zero',sign(d$effect),d$zero_bh),
    summ('GSEA',sign(go$NES),go$bh),summ('ORA',ifelse(ora$side=='higher',1,-1),ora$bh),
    summ('CAMERA',ifelse(cam$Direction=='Up',1,-1),cam$bh)),'families.tsv')
cols <- c('instrument','sample','group','culture_id','prep_id','split_relation','unit_source','pairing','pair_id',
 'pairing_source','prep_batch','run_batch','injection_order','run_source','qc_ref')
put(s[,..cols],'records_template.tsv')
# 合成测试证明缺少旧常量时历史回归可明确跳过，正式表保持不变。
missing <- new_dir(file.path(root,'absent_history_test'))
skip <- history(base,d,t,go,writer(missing),missing,missing,'')
stopifnot(nrow(skip)>0,all(skip$status=='未执行'))
# 此调用只在独立验收脚本中。不得改变此前锁定的正式输出。
project <- yaml::read_yaml('project.yml')
hdir <- file.path('03_outputs/exports/independent_20261221',project$current_proteomics$report_run_id)
partial <- new_dir(file.path(root,'missing_panel_test'))
zpart <- history(base,d,t,go,writer(partial),hdir,missing,'')
if(file.exists(file.path(hdir,'actin_candidates.tsv')))stopifnot(zpart[check=='old definition vs original IDs',status]!='未执行',
  zpart[check=='bidirectional vs previous panel',status]=='未执行')
hist <- history(base,d,t,go,put,hdir,'03_outputs/exports/paper_screen_20261222_fig1A','03_outputs/manifest/paper_screen_20261222_fig1A/sha256.tsv')
for(path in dirs[1:4])check_lock(path,'output.lock.tsv')
put(data.table(role=c('original','alternate','empty','synthetic'),directory=dirs[1:4],locked=TRUE),'runs.tsv')
lock(root,'output.lock.tsv')
cat('PASS current evidence checks. Review regression separately.',format(Sys.time()),'\n')

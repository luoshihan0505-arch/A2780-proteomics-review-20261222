# 仅合成数据。主程序的定量模型、检验、集合、挑选、图表函数均直接调用。
source('02_code/review_fix/common.R',encoding='UTF-8')
for(n in c('design','figures','tests/design_test','tests/figures_test'))source(file.path(code,paste0(n,'.R')),encoding='UTF-8')
args <- commandArgs(TRUE)
stopifnot(length(args)==1L,grepl('^[A-Za-z][A-Za-z0-9_]*$',args))
root <- new_dir(file.path(result_dir,args))
log_setup(root)
cat('SYNTHETIC TESTS ONLY\n')
test_design(new_dir(file.path(root,'units')))
test_figures(new_dir(file.path(root,'graphics')))
# 与项目主参数相同。模拟测试可在仅有源码的副本独立执行，无需项目或供应商配置。
cfg <- list(fold=1.5,fdr=.05,minimum=2L,min_size=15L,max_size=500L,seeds=20261221L)
writer(root)(as.data.table(cfg),'parameters.tsv')
# 生成 6 列互相交错的合成观测，变化组既有上调也有下调。旧分母、旧阈值与真实数据路径无关。
fake <- function(dir,scenario='both',request=c('SET_A','SET_B'),plot=TRUE){
  dest <- new_dir(file.path(root,dir))
  global <- new_dir(file.path(dest,'global'))
  put <- writer(global)
  set.seed(74512L)
  g <- rep(c('A2780','A2780_DDP'),3)
  human <- paste0('synthetic_',seq_along(g))
  sampleinfo <- data.table(sample=human,instrument=human,group=g,minute=seq_along(g))
  n <- 160L
  ids <- sprintf('SIM%03d',seq_len(n))
  genes <- sprintf('G%03d',seq_len(n))
  shift <- c(rep(2,20),rep(-2,20),rep(0,n-40L))
  if(scenario=='reversed')shift <- -shift
  if(scenario=='null') shift[] <- 0
  mat <- outer(shift,as.numeric(g=='A2780_DDP'))+matrix(rnorm(n*6L,sd=.08),n)+18
  pgmat <- 2^mat
  rownames(pgmat) <- ids;colnames(pgmat) <- human
  for(i in 1:5){
   pat <- list(c(3,0),c(0,3),c(3,1),c(1,3),c(2,2))[[i]]
   for(j in 1:2)pgmat[140+i,which(g==unique(g)[j])[seq_len(3-pat[j])]] <- NA_real_
  }
  pgmat[147,1:2] <- c(0,-2);pgmat[148,1:2] <- c(Inf,NaN)
  pgmat[!is.finite(pgmat)|pgmat<=0] <- NA_real_
  total <- colSums(pgmat,na.rm=TRUE)
  normmat <- sweep(pgmat,2,max(total)/total,'*')
  xref <- data.table(source_row=seq_len(n)+1L,accession=ids,group_id=ids,gene=genes,
    single=TRUE,exclude=seq_len(n)==146L)
  validate_keys(sampleinfo,human,ids)
  source(file.path(code,'02_models.R'),local=TRUE,encoding='UTF-8')
  # 测试层提供合成的肽段支持标记；另由真实谱库复算核查实际序列。
  d[,':='(n_seq=2L,n_agree=as.integer(ifelse(gene=='G002',1,2)))]
  ann <- list(SET_A=genes[1:20],SET_B=genes[21:40],SET_C=genes[61:85],SMALL=genes[2:5])
  if(scenario=='null'){
   # 仅检验成分分散的集合，构造和处理无关的无显著情形。
   ann <- list(NULL_SET=genes[seq(1,130,4)],SMALL=genes[91:94])
  }
  if(scenario=='no_sets')ann <- list(SMALL=genes[91:94])
  gmt <- file.path(dest,'synthetic.gmt')
  writeLines(vapply(names(ann),function(s)paste(c(s,'synthetic',ann[[s]]),collapse='\t'),''),gmt)
  lib <- analyse_sets(gmt,list(ranked=repdata,y=yv,design=design),cfg,put)
  d <- finish_global(d,xref,repdata,lib,cfg,put)
  lock(global,'global.lock.tsv')
  topic <- topic_analysis(d,repdata,lib,list(ids=request,reason='synthetic',version='test',when='test_only'),cfg,writer(dest))
  audit_bh(global,d,topic$hits,lib,cfg,writer(dest))
  rows <- read_t(file.path(global,'row_accounting.tsv'))
  count_steps(rows,d,topic,lib,cfg,writer(dest))
  if(plot)render_figures(d,topic$hits,topic$walk,topic$focus,cfg,new_dir(file.path(dest,'figures')),'Synthetic test only')
  check_lock(global,'global.lock.tsv')
  list(d=d,rows=rows,go=lib$gsea,focus=topic$focus,hits=topic$hits,walk=topic$walk,ranked=repdata,global=global)
}
a <- fake('two_sides')
b <- fake('replacement',request='SET_C')
e <- fake('no_topic',request=character())
rev <- fake('reversed','reversed')
neg <- fake('negative_only',request='SET_B')
pos <- fake('positive_only',request='SET_A')
nul <- fake('null','null',request='NULL_SET')
bounds <- fake('invalid_topics',request=c('MISSING','SMALL'))
nog <- fake('no_eligible_sets','no_sets',request='SMALL')
tests <- rbind(compare_globals(a$global,b$global,'replacement'),compare_globals(a$global,e$global,'empty'))
writer(root)(tests,'invariance.tsv')
stopifnot(all(tests$passed))
checks <- list()
check <- function(case,result,evidence){
 stopifnot(length(result)==1L,isTRUE(result))
 cat('PASS',case,evidence,'\n')
 checks[[case]] <<- data.table(test=case,status='通过',evidence=as.character(evidence))
}
check('sign_and_fill',all(c('G001','G021','G002')%in%a$hits$gene) &&
 all(a$hits[gene%in%c('G001','G021'),strict]) && !a$hits[gene=='G002',strict] &&
 a$hits[gene=='G001',effect]>0 && a$hits[gene=='G021',effect]<0, 'two_sides/figures/panel_c.tsv')
check('opposite',rev$focus[pathway=='SET_A',NES]<0 && rev$focus[pathway=='SET_B',NES]>0 &&
 a$focus[pathway=='SET_A',NES]>0 && a$focus[pathway=='SET_B',NES]<0,'reversed/focus.tsv')
check('negative_peak',neg$focus$NES<0 && all(neg$hits$effect<0) && nrow(neg$hits)>0 &&
 which(neg$walk$peak)==which.min(neg$walk$score) &&
 all(neg$walk$leading==(neg$walk$member & neg$walk$pos>which(neg$walk$peak))),'negative_only/walk.tsv')
check('one_way',nrow(pos$hits)>0 && !any(pos$hits$effect<0),'positive_only/topic_status.tsv')
check('not_significant',nrow(nul$go)>0 && all(nul$go$bh>=cfg$fdr) && !any(nul$d$primary),'null/global/gsea_all.tsv')
check('not_in_library',identical(bounds$focus$status,c('not_in_catalog','outside_size')),'invalid_topics/focus.tsv')
check('empty_library_after_size',!nrow(nog$go) && !nrow(nog$walk),'no_eligible_sets/focus.tsv')
check('empty_topic',nrow(e$hits)==0 && nrow(e$focus)==0,'no_topic/topic_status.tsv')
cases <- a$rows[141:148]
writer(root)(cases,'detection_examples.tsv')
check('detection',identical(cases$pattern[1:5],c('3/0','0/3','3/1','1/3','2/2')) &&
 all(!cases$in_ranking[1:4]) && all(is.na(cases$primary[1:4])) && cases$in_ranking[5] &&
 !is.na(cases$primary[5]) && cases$reason[6]=='flagged' && all(cases$n_parent[7:8]==2L & cases$n_ddp[7:8]==2L) &&
 identical(a$rows$source_row,2:161),'detection_examples.tsv')
check('NA_denominator',errors(manual_bh(c(.01,NA,.1)),c(.03,NA,.15))<tol,'0.01,NA,0.1 -> 0.03,NA,0.15')
expect_error <- function(expr)inherits(try(force(expr),silent=TRUE),'try-error')
s <- data.table(instrument=letters[1:6],sample=LETTERS[1:6])
check('sample_mismatch',expect_error(validate_keys(s,letters[2:7],c('p','q'))),'unexpected column must fail')
check('duplicate_protein',expect_error(validate_keys(s,letters[1:6],c('p','p'))),'duplicate protein must fail')
check('duplicate_accession',expect_error(validate_keys(s,letters[1:6],c('p;x','p;y'))),'duplicate leading accession must fail')
check('duplicate_sample',expect_error(validate_keys(copy(s)[2,sample:="A"],letters[1:6],c('p','q'))),'duplicate sample must fail')
# 两个边界都包含，14和501均应被排除。使用合成 ID。
boundary <- setNames(lapply(c(14,15,500,501),function(k)paste0("b",seq_len(k))),c("below","minimum","maximum","above"))
accepted <- restrict_sets(boundary,paste0("b",1:550),cfg)
check('set_size_bounds',identical(names(accepted),c("minimum","maximum")),'14 and 501 excluded, 15 and 500 included')
check('unavailable_is_NA',all(is.na(bounds$focus$significant)) && all(is.na(nog$focus$significant)) && nrow(bounds$hits)>0 && all(is.na(bounds$hits$either_leading)),'invalid_topics/focus.tsv')
# 非显著负向结果的并列谷值。零权重成员横跨谷底时必须与 fgsea 报告的前缘逐个 ID 一致。
rr <- data.table(gene=sprintf("g%03d",1:30),signed_t=c(6,6,5,5,5,4,3,3,3,3,1,1,1,0,0,0,0,-1,-2,-3,-4,-4,-4,-5,-5,-5,-5,-6,-6,-6))
sel <- c(4,10,12,14,15,16,17,18,19,20,21,23,24,25,29)
z <- rank_enrichment(rr,list(SET_A=rr$gene[sel]),cfg)
w <- walk_one(rr,'SET_A',rr$gene[sel],z)
writer(root)(w,'tied_negative_walk.tsv');writer(root)(z,'tied_negative_gsea.tsv')
check('tied_negative',z$NES<0 && z$bh>cfg$fdr && sum(w$peak)==1 && sum(w$leading)==z$lead_n &&
 setequal(w$gene[w$leading],strsplit(z$lead,';',fixed=TRUE)[[1]]),'tied_negative_walk.tsv')
writer(root)(rbindlist(checks),'tests.tsv')
lock(root,'output.lock.tsv')
cat('PASS all synthetic scenarios\n')

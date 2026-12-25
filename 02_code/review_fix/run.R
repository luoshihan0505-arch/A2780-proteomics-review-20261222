# 工程根运行。每轮固定主参数，只改变最后的专题请求。结果写新目录，绝不覆盖既有目录。
source("02_code/review_fix/common.R",encoding='UTF-8')
source(file.path(code,'design.R'),encoding='UTF-8')
source(file.path(code,'figures.R'),encoding='UTF-8')
args <- commandArgs(TRUE)
stopifnot(length(args)%in%c(2L,3L),grepl('^[A-Za-z][A-Za-z0-9_]*$',args[1]),args[2]%in%c('original','alternate','empty'))
root <- new_dir(file.path(result_dir,args[1]))
log_setup(root)
cat('START',format(Sys.time()),'real vendor quantification',args,'\n')
cfg <- base_config()
out <- file.path('03_outputs/exports',basename(source_dir))
manroot <- file.path('03_outputs/manifest',basename(source_dir))
verified <- read_t(file.path(sealed_dir,'inputs_verified.tsv'))
norm <- function(x)normalizePath(x,winslash="/",mustWork=TRUE)
sha <- function(x)digest::digest(file=x,algo="sha256",serialize=FALSE)
record <- function(files,role)data.table(role=role,path=norm(files),bytes=file.size(files),sha256=hash(files))
stopifnot(all(verified$verified),!anyDuplicated(verified$path),all(file.size(verified$path)==verified$bytes),
 all(abs(as.numeric(file.mtime(verified$path))-verified$modified)<1e-4))
global <- new_dir(file.path(root,'global'))
put <- writer(global)
put(as.data.table(cfg[c('fold','fdr','min_size','max_size','seeds','minimum')]),'parameters.tsv')
mode0 <- 'screen'
source(file.path(code,'01_inputs.R'),encoding='UTF-8')
dest <- new_dir(file.path(root,'design'))
record_path <- Sys.getenv('A2780_DESIGN_NOTE','')
if(nzchar(record_path)) options(review_fix.culture_record=record_path)
records <- design_sequence(sampleinfo,raws)
if(length(args)==3L){
 # 只有完整且有出处的实验记录可作为第三参数，替换时按 instrument 匹配保留仪器证据。
 added <- read_t(args[3L])
 stopifnot(!anyDuplicated(added$instrument),setequal(added$instrument,records$instrument))
 added <- added[match(records$instrument,added$instrument)]
 for(n in setdiff(names(added),'instrument')){
   if(n %in% names(records) && any(!is.na(records[[n]]) & (is.na(added[[n]])|as.character(records[[n]])!=as.character(added[[n]]))))stop('Contradictory record: ',n)
   set(records,j=n,value=added[[n]])
 }
 writer(dest)(record(args[3L],'design'),'additional_records.tsv')
}
assessment <- design_check(sampleinfo,records,dest)
cat('DESIGN',assessment$mode,'\n')
stopifnot(assessment$mode%in%c('exploratory','verified','blocked'))
if(assessment$mode=='blocked'){
 a <- assessment$samples
 if(isTRUE(assessment$status$repeated_unit) && !assessment$status$split_conflict && all(complete.cases(a[,.(culture_id,prep_id,unit_source,split_relation)]))){
   yy <- log2(normmat); colnames(yy) <- sampleinfo$instrument
   agg <- collapse_design_example(yy,a)
   writer(dest)(cbind(data.table(accession=rownames(yy)),as.data.table(agg)),'culture_log2_descriptive.tsv')
 }
 stop('Design blocked. Review the unit and batch tables before fitting.')
}
if(assessment$mode=='exploratory')cat('Replicate-level attribution withheld. Computation treats six columns as observations for an exploratory comparison only.\n')
source(file.path(code,'02_models.R'),encoding='UTF-8')
lib <- analyse_sets(gmt,list(ranked=repdata,y=yv,design=design),cfg,put)
source(file.path(code,'04_peptides.R'),encoding='UTF-8')
d <- finish_global(d,xref,repdata,lib,cfg,put)
lock(global,'global.lock.tsv')
cat('GLOBAL LOCKED',format(Sys.time()),'tested',nrow(d),'ranked',nrow(repdata),'sets',nrow(lib$gsea),'\n')
# 专题从此处开始，对照和回归程序没有回写能力。
topic_dir <- new_dir(file.path(root,'topic'))
topic <- topic_analysis(d,repdata,lib,choose_topic(args[2],lib,cfg),cfg,writer(topic_dir))
audit_bh(global,d,topic$hits,lib,cfg,writer(root))
count_steps(read_t(file.path(global,'row_accounting.tsv')),d,topic,lib,cfg,writer(root))
render_figures(d,topic$hits,topic$walk,topic$focus,cfg,new_dir(file.path(root,'figures')),
  if(assessment$mode=='exploratory')'Exploratory comparison of six injections. Biological independence and batch assignment unverified.' else 'Comparison of the two recorded groups.')
check_lock(global,'global.lock.tsv')
writeLines(capture.output(sessionInfo()),file.path(root,'session_end.txt'))
lock(root,'output.lock.tsv')
cat('PASS',format(Sys.time()),root,'\n')

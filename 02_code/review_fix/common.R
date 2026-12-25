options(stringsAsFactors=FALSE,warn=1,digits=15,scipen=3)
invisible(Sys.setlocale("LC_COLLATE","C"))
.libPaths(c(file.path(getwd(),"renv/library/windows/R-4.6",R.version$platform),.libPaths()))
suppressPackageStartupMessages({ library(data.table);library(limma);library(fgsea);library(BiocParallel);library(digest) })
setDTthreads(2L)
code <- '02_code/review_fix'
source_dir <- '02_code/independent_20261221'
result_dir <- '03_outputs/exports/review_fix'
sealed_dir <- '03_outputs/manifest/review_fix'
tol <- 1e-10 # 每个字段按唯一键匹配，绝对误差；缺失位置必须相同。曲线以 1e-8 核对峰。
read_t <- function(f) fread(f,sep='\t',encoding='UTF-8',na.strings='NA',showProgress=FALSE)
hash <- function(x) toupper(unname(as.character(tools::sha256sum(x))))
new_dir <- function(path){
 if(file.exists(path) || !dir.create(path,recursive=TRUE))stop('Output exists or cannot create: ',path)
 path
}
writer <- function(root) function(x,n){
 stopifnot(!grepl('[/\\\\]',n),is.data.frame(x))
 f <- file.path(root,n); tmp <- paste0(f,'.part')
 stopifnot(!file.exists(f), !file.exists(tmp))
 fwrite(x,tmp,sep='\t',na='NA',quote='auto',compress=if(endsWith(n,'.gz')) 'gzip' else 'none')
 stopifnot(file.rename(tmp,f))
}
validate_keys <- function(samples, columns, protein_groups){
 stopifnot(nrow(samples)==length(columns),!anyDuplicated(columns),!anyNA(columns),
  !anyNA(samples$instrument),!anyNA(samples$sample),!anyDuplicated(samples$instrument),
  !anyDuplicated(samples$sample),setequal(samples$instrument,columns),
  !anyNA(protein_groups),!anyDuplicated(protein_groups),all(nzchar(protein_groups)),
  !anyDuplicated(sub(';.*$','',protein_groups)))
}
# 输入中只有末段 focus 是专题。配置只读到该键为止，专题内容在全库锁定后才交给分析。
base_config <- function(){
 con <- file(file.path(source_dir,'inputs.yml'),open='rt',encoding='UTF-8')
 on.exit(close(con)); lines <- character()
 repeat{
   x <- readLines(con,n=1L,warn=FALSE)
   if(!length(x)||grepl('^focus[ ]*:',x))break
   lines <- c(lines,x)
 }
 cfg <- yaml::yaml.load(paste(lines,collapse='\n'),eval.expr=FALSE)
 cfg$minimum <- 2L
 pr <- yaml::read_yaml('project.yml')
 stopifnot(is.null(cfg$focus), cfg$fold==1.5,cfg$fdr==.05,cfg$min_size==15L,
           cfg$max_size==500L,cfg$seeds==20261221L,pr$effect_flag==cfg$fold,pr$fdr==cfg$fdr)
 cfg
}
log_setup <- function(dest){
 writeLines(c(paste('start',format(Sys.time(),'%FT%T%z')),paste(commandArgs(),collapse=' '),
  paste('tolerance',tol,'curve_tolerance',1e-8),capture.output(sessionInfo())),file.path(dest,'runtime.txt'))
 files <- list.files(code,pattern='[.]R$',full.names=TRUE,recursive=TRUE)
 writer(dest)(data.table(file=files,sha256=hash(files)),'code_at_start.tsv')
}
lock <- function(path,name){
 fs <- list.files(path,recursive=TRUE,full.names=FALSE)
 fs <- fs[fs!=name]
 writer(path)(data.table(file=fs,sha256=hash(file.path(path,fs))),name)
}
check_lock <- function(path,name){
 z <- read_t(file.path(path,name))
 stopifnot(nrow(z)>0,!anyDuplicated(z$file),all(hash(file.path(path,z$file))==toupper(z$sha256)))
}
for(mod in c('03_sets','05_decisions','06_topic','validate')) source(file.path(code,paste0(mod,'.R')),encoding='UTF-8')

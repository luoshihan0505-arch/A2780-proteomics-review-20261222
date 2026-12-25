# 在工程根运行。只读核对供应商交付、参考库及已审查代码；大 RAW 以流方式验 SHA-256。
options(stringsAsFactors=FALSE)
.libPaths(c(file.path(getwd(),"renv/library/windows/R-4.6",R.version$platform),.libPaths()))
suppressPackageStartupMessages(library(data.table))
base <- '02_code/independent_20261221'
out <- '03_outputs/manifest/review_fix'
dir.create(out, recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'inputs_verified.tsv')))stop('Verification already recorded in this output directory')
read <- function(f) fread(f,encoding="UTF-8",sep="\t",na.strings="NA")
digest_files <- function(f) toupper(unname(as.character(tools::sha256sum(f))))
cat(format(Sys.time()),' Verification only. No spectrum processing.\n')
c0 <- read('03_outputs/manifest/public_core_20261222/analysis_only_sha256.tsv')
snap <- '03_outputs/exports/public_core_20261222/analysis_only'
id <- system2('git',c('-C',snap,'rev-parse','HEAD'),stdout=TRUE)
stopifnot(identical(id,'060ff1ceefa04ff4a2ec04a6c0a44f864b35572b'),nrow(c0)==17L,!anyDuplicated(c0$path))
c0[,':='(source_ok=digest_files(path)==toupper(local_sha256),public_ok=digest_files(file.path(snap,path))==toupper(review_sha256),commit=id)]
fwrite(c0,file.path(out,'baseline.tsv'),sep='\t')
stopifnot(all(c0$source_ok & c0$public_ok))
s <- read(file.path(base,'input_seal.tsv'))
stopifnot(!anyDuplicated(s$path),all(file.exists(s$path)))
s[,':='(actual_bytes=file.size(path),modified=as.numeric(file.mtime(path)),verified_sha=NA_character_)]
for(i in seq_len(nrow(s))){
 s[i,verified_sha:=digest_files(path)]
 cat(i,s$role[i],as.character(s$bytes[i]),s$verified_sha[i]==toupper(s$sha256[i]),format(Sys.time()),'\n');flush.console()
}
s[,verified:=verified_sha==toupper(sha256)&actual_bytes==bytes & as.numeric(file.mtime(path))==modified]
stopifnot(all(s$verified))
fwrite(s,file.path(out,'inputs_verified.tsv'),sep='\t',na='NA')
cat('PASS',nrow(s),'SHA-256 matches\n')

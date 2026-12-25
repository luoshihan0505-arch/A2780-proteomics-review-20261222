# 第一站只认公司原件，文件名取自配置，不以旧样本表、候选表或差异表作为定量输入。
top <- cfg$instrument_root
matchroot <- file.path(top,paste0("Match_result-",cfg$supplier_id))
result <- file.path(top,"result",paste0("Result-",cfg$supplier_id))
rawdir <- file.path(top,paste0("Raw_file-",cfg$supplier_id))
fp <- c(pg=file.path(matchroot,"report.pg_matrix.tsv"),pr=file.path(matchroot,"report.pr_matrix.tsv"),
 fasta=file.path(matchroot,cfg$fasta), export=file.path(result,"3.ProtExprQuantification/all_sample.xls"),
 mapping=file.path(top,"report",paste0("Report-",cfg$report_id),"report.html"))
gmt <- file.path(out,paste0("c5.go.",names(cfg$reference_sha),".v2026.2.Hs.symbols.gmt"))
stopifnot(all(file.exists(c(fp,gmt))),all(file.size(c(fp,gmt))>0))
inputs <- record(fp,"vendor")
ref <- record(gmt,"reference")
stopifnot(all(toupper(ref$sha256)==unlist(cfg$reference_sha)))
ref[,url:=paste0(cfg$reference_base,basename(path))]
# 直接从公司报告的三列取仪器号、样本和分组，禁止凭后缀判断是否配对。
web <- readLines(fp["mapping"],warn=FALSE,encoding="UTF-8")
rows <- grep("<tr><td[^>]*>FPEP[0-9]+-1A</td>",web,value=TRUE)
sampleinfo <- rbindlist(lapply(rows,function(r){
 fields <- regmatches(r,gregexpr("(?<=>)[^<>]+(?=</td>)",r,perl=TRUE))[[1]]
 stopifnot(length(fields)==3)
 data.table(instrument=fields[1],sample=fields[2],group=fields[3])
}))
stopifnot(nrow(sampleinfo)==6L,!anyDuplicated(sampleinfo$instrument),!anyDuplicated(sampleinfo$sample),
 setequal(sampleinfo$sample,c(paste0("A2780_",1:3),paste0("A2780_DDP_",1:3))),
 all(sub("_[1-3]$","",sampleinfo$sample)==sampleinfo$group))
# 读取 RAW 头偏移 40 的 8 字节 FILETIME。仅作相对次序代理，并非仪器日志中的真批次。
raws <- list.files(rawdir,pattern="[.]raw$",full.names=TRUE)
stopifnot(length(raws)==6L)
raws <- raws[match(sampleinfo$instrument,sub("^.*_(FPEP[0-9]+-1A)[.]raw$","\\1",raws))]
stopifnot(!anyNA(raws),all(file.size(raws)>10000))
hdr <- function(f){
 con <- file(f,"rb");on.exit(close(con));x <- readBin(con,"raw",n=8192L)
 stopifnot(length(x)==8192L)
 c(seconds=sum(as.numeric(x[41:48]) * 256^(0:7))/1e7-11644473600)
}
time <- vapply(raws,hdr,0)
stopifnot(!anyDuplicated(time),diff(range(time))<86400)
sampleinfo[,':='(file=basename(raws),order_proxy=rank(time),minute=(time-min(time))/60,
 header_utc=format(as.POSIXct(time,origin="1970-01-01",tz="UTC"),"%Y-%m-%dT%H:%M:%OS3",tz="UTC"))]
raw_record <- fread(file.path(manroot,"raw_sha.csv"),encoding="UTF-8")
stopifnot(setequal(norm(raws),norm(raw_record$Path)),all(nchar(raw_record$Hash)==64))
raw_rec <- data.table(role="vendor_raw_header_verified_hash",path=norm(raw_record$Path),bytes=file.size(raw_record$Path),sha256=raw_record$Hash)
input_log <- rbindlist(list(inputs,ref,raw_rec),fill=TRUE)
keypos <- match(input_log$path,norm(verified$path))
stopifnot(!anyNA(keypos),nrow(verified)==nrow(input_log),!anyDuplicated(keypos),
  all(toupper(input_log$sha256)==toupper(verified$verified_sha[keypos])))
put(input_log,"input_manifest.tsv")
setorder(sampleinfo,order_proxy)
raws <- raws[match(sampleinfo$file,basename(raws))]
stopifnot(identical(basename(raws),sampleinfo$file), !anyDuplicated(raws))
keys <- sampleinfo$instrument
human <- sampleinfo$sample
nread <- if(mode0=="pilot")1000L else Inf
pg <- fread(fp["pg"],nrows=nread,encoding="UTF-8",na.strings=c("NA",""))
supplier <- fread(fp["export"],encoding="UTF-8",na.strings=c("NA",""))
validate_keys(sampleinfo, names(pg)[-1],pg$Protein.Group)
stopifnot(ncol(pg)==7L,setequal(names(pg)[-1],keys),all(human %in% names(supplier)),!anyDuplicated(pg$Protein.Group),!anyDuplicated(supplier$Protein))
accessions <- sub(";.*$","",pg$Protein.Group)
ix <- match(accessions,supplier$Protein)
stopifnot(!anyNA(ix),!anyDuplicated(accessions))
if(mode0=="screen")stopifnot(nrow(pg)==nrow(supplier),setequal(accessions,supplier$Protein))
pgmat <- as.matrix(pg[,..keys])
vend <- as.matrix(supplier[ix,..human])
pgmat[!is.finite(pgmat) | pgmat<=0] <- NA_real_
vend[!is.finite(vend) | vend<=0] <- NA_real_
stopifnot(identical(unname(is.na(pgmat)),unname(is.na(vend))))
# 先在小试估计每列常数是否能还原公司输出。全量以所有有效行的总量重新构造该常数。
total <- colSums(pgmat,na.rm=TRUE)
measured <- apply(vend/pgmat,2,median,na.rm=TRUE)
fac <- if(mode0=="pilot")measured else max(total)/total
normmat <- t(t(pgmat)*as.numeric(fac))
err <- max(abs(normmat/vend-1),na.rm=TRUE)
stopifnot(is.finite(err),err<1e-7)
colnames(normmat) <- colnames(pgmat) <- human
rownames(normmat) <- rownames(pgmat) <- accessions
sampleinfo[,':='(sample_total=as.numeric(total),multiplier=as.numeric(fac),vendor_factor=as.numeric(measured),
 n_observed=colSums(is.finite(pgmat)),n_na=colSums(is.na(pgmat)),max_relative_error=apply(abs(normmat/vend-1),2,max,na.rm=TRUE))]
put(sampleinfo,"samples.tsv")
cat("pg rows",nrow(pg),"valid",sum(is.finite(pgmat)),"max relative error",err,"\n")
# 直接从实际搜索用 Swiss-Prot FASTA 解析 accession 与 GN。空基因名保留，功能层排除。
fasta <- readLines(fp["fasta"],warn=FALSE)
ishead <- startsWith(fasta,">"); htext <- fasta[ishead]
dbid <- sub("^>[^|]+[|]([^|]+)[|].*$","\\1",htext)
gn <- ifelse(grepl(" GN=",htext),sub("^.* GN=([^ ]+).*$","\\1",htext),NA_character_)
stopifnot(!anyDuplicated(dbid),all(grepl("^>sp[|]",htext)))
dbseq <- vapply(split(fasta[!ishead],cumsum(ishead)[!ishead]),paste0,"",collapse="",USE.NAMES=FALSE)
stopifnot(length(dbseq)==length(dbid),all(nchar(dbseq)>0))
db <- data.table(accession=dbid,gene=gn,sequence=chartr("I","L",dbseq))
prtest <- fread(fp["pr"],nrows=1000,encoding="UTF-8")
stopifnot(all(c("Protein.Group","Proteotypic","Stripped.Sequence","Modified.Sequence","Precursor.Charge",keys)%in%names(prtest)))
cat("FASTA",nrow(db),"precursor sample",nrow(prtest),"\n")
if(mode0=="screen"){
 idx <- match(accessions,dbid)
 xref <- data.table(source_row=seq_len(nrow(pg))+1L,group_id=pg$Protein.Group,accession=accessions,
  gene=gn[idx],vendor_gene=supplier$Gene[ix],description=supplier$Description[ix],single=!grepl(";",pg$Protein.Group,fixed=TRUE),
  in_fasta=!is.na(idx),exclude=grepl("(^|;)(REV_|CON_|DECOY_|CONTAMINANT|REVERSE)",pg$Protein.Group,ignore.case=TRUE))
 xref[,gene_match:=gene==vendor_gene]
 stopifnot(all(xref$in_fasta | xref$exclude))
 put(xref,"protein_identity.tsv")
 put(cbind(xref[,.(source_row,accession)],as.data.table(pgmat)),"pg_values.tsv")
 put(cbind(xref[,.(source_row,accession)],as.data.table(normmat)),"scaled_values.tsv")
}

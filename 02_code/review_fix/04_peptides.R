# 匹配肽段证据。先固定一个修饰状态和电荷态的前体，再在每份样本内按序列取中位数。
pre <- fread(fp["pr"],encoding="UTF-8",na.strings=c("","NA"))
pre[,vendor_line:=.I+1L]
pre <- pre[Proteotypic==1L & Protein.Group %chin% d[single==TRUE,accession]]
keycols <- c("Protein.Group","Modified.Sequence","Precursor.Charge")
stopifnot(all(keycols %in% names(pre)),!anyDuplicated(pre[,..keycols]))
px <- as.matrix(pre[,..keys])
pre[,common:=rowSums(is.finite(px) & px>0)==6L]
pre[,sequence_il:=chartr("I","L",Stripped.Sequence)]
eligible <- unique(pre[common==TRUE,sequence_il])
if(!length(eligible)){
 d[,`:=`(n_seq=0L,n_agree=0L,median_peptide=NA_real_)]
 put(data.table(accession=character(),sequence_il=character(),same=logical()),"peptides.tsv.gz")
 put(pre[,.(Protein.Group,vendor_line,common,valid=rep(FALSE,.N))],"precursor_audit.tsv.gz")
} else {
stopifnot(all(grepl("^[A-Z]+$",eligible)))
# 反查 FASTA：按序列前六个字符索引各蛋白中的每个位置，作全长精确核对。
# '| '中的分隔符防止跨蛋白匹配。多位点命中同一蛋白只算一个所有者。
owners_of <- function(peps,library){
 len <- min(6L,min(nchar(peps)))
 stops <- nchar(peps)
 heads <- substr(peps,1L,len)
 bins <- split(seq_along(peps),heads)
 hnames <- names(bins)
 all_hits <- vector("list",ceiling(nrow(library)/400))
 for(block in seq_along(all_hits)){
  sel <- seq.int((block-1L)*400L+1L,min(nrow(library),block*400L))
  seqs <- library$sequence[sel]
  letters <- paste(seqs,collapse="|")
  start <- c(1L,head(cumsum(nchar(seqs)+1L),-1L)+1L)
  sites <- seq_len(nchar(letters)-len+1L)
  prefix <- substring(letters,sites,sites+len-1L)
  bi <- fastmatch::fmatch(prefix,hnames,nomatch=0L)
  idx <- which(bi>0L)
  if(!length(idx))next
  options_here <- bins[bi[idx]]
  who <- unlist(options_here,use.names=FALSE)
  pos <- rep(idx,lengths(options_here))
  keep <- substring(letters,pos,pos+stops[who]-1L)==peps[who]
  if(any(keep)){
   all_hits[[block]] <- unique(data.table(peptide=who[keep],owner=sel[findInterval(pos[keep],start)]))
  }
 }
 hits <- rbindlist(all_hits)
 if (!nrow(hits)) return(data.table(owners=integer(),unique_id=character(),sequence_il=character()))
 count <- hits[,.(owners=.N,unique_id=if(.N==1L)library$accession[owner[1]] else NA_character_),by=peptide]
 count[,sequence_il:=peps[peptide]]
 count[,peptide:=NULL]
 count
}
# 用有嵌套、末端、共享、跨蛋白假匹配的微型例子先检验搜索函数。
dummy <- data.table(accession=c("A","B","C"),sequence=c("MWWRABCDEF","ABCDEFXYZ","THEAAAABB"))
ut <- owners_of(c("ABCDEF","RABCDEF","AAAABB","DEFABC","THEAAAB"),dummy)
stopifnot(ut[sequence_il=="ABCDEF",owners]==2L,ut[sequence_il=="RABCDEF",unique_id]=="A",
          ut[sequence_il=="AAAABB",unique_id]=="C",!"DEFABC" %in% ut$sequence_il)
owners <- owners_of(eligible,db)
stopifnot(!anyDuplicated(owners$sequence_il))
mt <- match(pre$sequence_il,owners$sequence_il)
pre[,':='(owners=owners$owners[mt],unique_id=owners$unique_id[mt])]
pre[,valid:=common & !is.na(unique_id) & unique_id==Protein.Group & owners==1L]
pre[,reason:=fcase(!common,"missing_in_precursor",is.na(owners),"no_match",owners>1,"shared",valid,"kept",default="other_accession")]
put(pre[,.(Protein.Group,vendor_line,Stripped.Sequence,Modified.Sequence,Precursor.Charge,sequence_il,common,owners,unique_id,reason)],"precursor_audit.tsv.gz")
if(!any(pre$valid)) {
 d[,`:=`(n_seq=0L,n_agree=0L,median_peptide=NA_real_)]
 put(data.table(accession=character(),sequence_il=character(),same=logical()),"peptides.tsv.gz")
} else {
summ <- pre[valid==TRUE,c(list(lines=paste(vendor_line,collapse=","),precursors=.N,original=paste(unique(Stripped.Sequence),collapse=";")),
                     lapply(.SD,median)),by=.(accession=Protein.Group,sequence_il),.SDcols=keys]
lg <- log2(t(t(as.matrix(summ[,..keys]))*as.numeric(fac)))
summ[,pep_log2fc:=rowMeans(lg[,resistant,drop=FALSE])-rowMeans(lg[,parent,drop=FALSE])]
summ[,same:=sign(pep_log2fc)==sign(d$effect[match(accession,d$accession)])]
support <- summ[,.(n_seq=.N,n_agree=sum(same),median_peptide=median(pep_log2fc)),by=accession]
stopifnot(!anyNA(summ$same),all(is.finite(summ$pep_log2fc)))
put(summ,"peptides.tsv.gz")
d[support,on="accession",':='(n_seq=i.n_seq,n_agree=i.n_agree,median_peptide=i.median_peptide)]
d[is.na(n_seq),':='(n_seq=0L,n_agree=0L)]
cat("Eligible sequence strings",length(eligible),"; supported protein-sequence pairs",nrow(summ),"\n")

}
}

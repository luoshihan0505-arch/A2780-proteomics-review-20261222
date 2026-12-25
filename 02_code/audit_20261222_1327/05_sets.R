# 事后核查。工程根运行 Rscript --vanilla --encoding=UTF-8 02_code/audit_20261222_1327/05_sets.R
# 可以把参数分成 A、B、C 三组分别运行，每组单线程。首轮输出固定命名，已有版本时另开子目录。
# A 复现原参数，单独换随机种子，再提高多层抽样精度。B 更换排序或权重，及同背景对照。
# C 看到 B 的效应排序结果接近阈值后，额外用与 A 高精度组相同的参数复算，保留两种结果。
source("02_code/audit_20261222_1327/env.R",encoding="UTF-8")
setDTthreads(1L)
task <- commandArgs(trailingOnly=TRUE)
if(!length(task)) task <- "all"
stopifnot(length(task)==1L, task %in% c("A","B","C","all"))
launch <- format(Sys.time(),"%Y%m%d_%H%M%S")
if(length(list.files(saved,pattern=paste0("^sets_(",if(task=="all")"A|B|C|all" else paste0(task,"|all"),")_inputs")))){
  saved <- file.path(saved,paste0("sets_repeat_",launch,"_",task))
  stopifnot(dir.create(saved,recursive=TRUE))
}
put <- function(x,stem) {
  fn <- file.path(saved,paste0("sets_",stem,".tsv"))
  part <- paste0(fn,".part")
  stopifnot(!file.exists(fn),!file.exists(part))
  fwrite(x,part,sep="\t",bom=TRUE,na="NA")
  stopifnot(file.rename(part,fn))
}
cat("START:",launch,"task=",task,"save=",saved,"\n",sep=" ")
print(sessionInfo())
s <- fread(file.path(code,"input_seal.tsv"),encoding="UTF-8")[role %in% c("vendor","reference")]
stopifnot(nrow(s)==8,all(file.exists(s$path)),all(file.size(s$path)==s$bytes),all(sha(s$path)==toupper(s$sha256)))
published <- dirname(prj$current_proteomics$report)
paths <- file.path(published,c("decisions.tsv","gsea_all.tsv","camera_all.tsv"))
seal <- fread(file.path(published,"delivery_sha256.tsv"))
stopifnot(all(sha(paths)==toupper(seal$sha256[match(basename(paths),seal$file)])))
put(rbind(s[,.(path,bytes,sha256)],data.table(path=paths,bytes=file.size(paths),sha256=sha(paths))),paste0(task,"_inputs"))
# 不读取旧排序或旧效应拟合。按公司分组、独立 FASTA 解析和原鉴定矩阵重建代表。
report <- readLines(s$path[5],encoding="UTF-8")
map <- grep("<tr><td[^>]*>FPEP[0-9]+-1A</td>",report,value=TRUE)
cells <- t(vapply(map,function(x)regmatches(x,gregexpr("(?<=>)[^<>]+(?=</td>)",x,perl=TRUE))[[1]],character(3)))
pg <- fread(s$path[1])
al <- fread(s$path[4],sep="\t",quote="")
stopifnot(all(colnames(pg)[-1]==cells[,1]),all(colnames(al)[4:9]==cells[,2]),all(sub(";.*","",pg[[1]])==al[[1]]))
X <- as.matrix(pg[,2:7])
Y <- as.matrix(al[,4:9])
X[X<=0] <- NA_real_
Y[Y<=0] <- NA_real_
tot <- colSums(X,na.rm=TRUE)
XX <- sweep(X,2,max(tot)/tot,"*")
stopifnot(all(is.na(Y)==is.na(XX)),max(abs(Y/XX-1),na.rm=TRUE)<1e-10)
z <- as.integer(cells[,3]=="A2780_DDP")
stopifnot(identical(z,rep(0:1,each=3L)))
e <- log2(XX)
ok <- rowSums(!is.na(e[,z==0]))>=2 & rowSums(!is.na(e[,z==1]))>=2
Z <- e[ok,]
design <- model.matrix(~z)
fit <- lmFit(Z,design)
T0 <- eBayes(fit,trend=TRUE,robust=TRUE)
df <- data.table(row=which(ok),pg=pg[[1]][ok],n=6-rowSums(is.na(Z)),A=rowMeans(Z,na.rm=TRUE),
                 eff=T0$coefficients[,2],t=T0$t[,2])
heads <- grep("^>",readLines(s$path[3]),value=TRUE)
ids <- sub("^>sp[|]([^|]+)[|].*","\\1",heads)
sym <- ifelse(grepl(" GN=",heads),sub("^.* GN=([^ ]+) .*","\\1",heads),NA_character_)
stopifnot(!anyDuplicated(ids),all(sub(";.*","",df$pg)%in%ids))
df$gene <- sym[match(df$pg,ids)]
rep1 <- unique(df[!is.na(gene)&!grepl(";",pg)][order(-n,-A,pg)],by="gene")
allgs <- unlist(lapply(s$path[s$role=="reference"],function(p){
  a <- strsplit(readLines(p),"\t",fixed=TRUE)
  setNames(lapply(a,function(g)intersect(g[-(1:2)],rep1$gene)),vapply(a,"[","",1))
}),recursive=FALSE)
cut_sets <- function(x)x[lengths(x)>=15 & lengths(x)<=500]
gs <- cut_sets(allgs)
focus <- cfg$focus
stats <- sort(setNames(rep1$t,rep1$gene),decreasing=TRUE)
fold <- sort(setNames(rep1$eff,rep1$gene),decreasing=TRUE)
rr <- rep1[n==6][order(-t,gene)]
gg <- cut_sets(lapply(allgs,intersect,rr$gene))
cy <- e[rr$row,]
rownames(cy) <- rr$gene
stopifnot(!anyDuplicated(stats),!anyDuplicated(names(gs)),all(focus%in%names(gs)))
# 稳定层固定为经发布指纹核对的名单。这里只检查其与各次显著集合中同向前缘的交集。
dec <- fread(paths[1])
stable <- dec[stable==TRUE & representative==TRUE,gene]
stopifnot(setequal(rep1$gene,dec[representative==TRUE,gene]),all(stable%in%rep1$gene))
ref_terms <- fread(paths[2])
original <- ref_terms[bh<.05,pathway]
orig_candidates <- dec[any_edge==TRUE,gene]
cat("tested",nrow(df),"representatives",length(stats),"sets",length(gs),"complete",nrow(rr),length(gg),"stable",length(stable),"\n")
enrich <- function(mode,st=stats,seed=20261221L,gpar=1,sz=101L,sets=gs){
  cat(format(Sys.time()),"BEGIN",mode,"\n")
  set.seed(seed)
  a <- fgsea::fgseaMultilevel(pathways=sets,stats=st,minSize=15,maxSize=500,sampleSize=sz,nPermSimple=10000,
        scoreType="std",gseaParam=gpar,eps=1e-20,BPPARAM=BiocParallel::SerialParam(progressbar=FALSE,RNGseed=seed))
  stopifnot(nrow(a)==length(sets),setequal(a$pathway,names(sets)))
  a[,bh:=p.adjust(pval,"BH",n=length(sets))]
  a[,lead_n:=lengths(leadingEdge)]
  pass <- a[!is.na(bh)&bh<.05]
  leads <- unlist(pass$leadingEdge,use.names=FALSE)
  aligned <- sign(fold[leads])==rep(sign(pass$NES),pass$lead_n)
  stopifnot(!anyNA(aligned))
  cand <- intersect(stable,leads[aligned])
  a[,leadingEdge:=vapply(leadingEdge,paste,"",collapse=";")]
  if(mode=="original"){
    k <- match(a$pathway,ref_terms$pathway)
    stopifnot(!anyNA(k),max(abs(a$bh-ref_terms$bh[k]))<1e-9,setequal(cand,orig_candidates))
  }
  put(a,paste0(mode,"_all"))
  put(data.table(gene=sort(stable),ref=sort(stable)%in%orig_candidates,retained=sort(stable)%in%cand),paste0(mode,"_stable"))
  out <- a[match(focus,pathway),.(run=mode,seed,genes=length(st),sample_size=sz,weight=gpar,
       tests=length(sets),significant=nrow(pass),lost=length(setdiff(original,pass$pathway)),gained=length(setdiff(pass$pathway,original)),
       stable_in_edge=length(cand),stable_lost=length(setdiff(orig_candidates,cand)),stable_gained=length(setdiff(cand,orig_candidates)),
       p_floor=sum(a$pval<=1e-20,na.rm=TRUE),unestimated=sum(is.na(a$pval)),pathway,size,ES,NES,pval,bh,log2err,lead_n)]
  print(out)
  out
}
if(task %in% c("A","all")){
  a_summary <- rbind(enrich("original"),enrich("seed_only",seed=20261223L),enrich("precision",seed=20261223L,sz=301L))
  put(a_summary,"A_summary")
}
if(task %in% c("B","all")){
  cam <- as.data.table(limma::camera(cy,lapply(gg,match,table=rr$gene),design,contrast=2,inter.gene.cor=.01,trend.var=TRUE,sort=FALSE),keep.rownames="pathway")
  cam[,bh:=p.adjust(PValue,"BH")]
  ref_cam <- fread(paths[3])
  stopifnot(setequal(cam$pathway,ref_cam$pathway),max(abs(cam$bh-ref_cam$bh[match(cam$pathway,ref_cam$pathway)]))<1e-9)
  put(cam,"camera_all")
  print(cam[pathway%in%focus])
  refit <- eBayes(lmFit(cy,design),trend=TRUE,robust=TRUE)$t[,2]
  b_summary <- rbind(enrich("effect",st=fold),enrich("complete",st=stats[names(stats)%in%rr$gene],sets=gg),
                    enrich("refit",st=sort(refit,decreasing=TRUE),sets=gg),enrich("unweighted",gpar=0))
  put(b_summary,"B_summary")
}
if(task %in% c("C","all")){
  c_summary <- enrich("effect_precision",st=fold,seed=20261223L,sz=301L)
  put(c_summary,"C_summary")
}
cat("PASS",format(Sys.time()),"task=",task,"\n")


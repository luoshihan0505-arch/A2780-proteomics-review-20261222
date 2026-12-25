# 1、2 设计核验。只在身份核对后附加实验记录，绝不由文件名后缀构造培养物或配对。
# 仅解析本项目 Thermo v66 的 8192 字节头。字段位置核对自 OpenTFRaw 4.0.0
# crates/opentfraw/src/{header,seq_row}.rs，https://pypi.org/project/opentfraw/4.0.0/
# 源码包 SHA256 7cc6bb155796e40902e75d5a3af61cbe1f2d7af0b72c255c1809aee835ea21d2
design_raw_header <- function(path) {
  con <- file(path,"rb")
  on.exit(close(con))
  b <- readBin(con, "raw", n=8192L)
  stopifnot(length(b)==8192L)
  # 下标参数为从 0 起算的字节偏移。只读原始嵌入文件名、方法、序列行号和瓶位等元数据。
  uint <- function(offset,n=4L) sum(as.numeric(b[offset+seq_len(n)]) * 256^(seq_len(n)-1))
  u16 <- function(offset,n) {
    if (!n) return("")
    stopifnot(offset+2*n<=length(b))
    intToUtf8(readBin(b[offset+seq_len(2*n)],integer(),size=2L,n=n,signed=FALSE,endian="little"))
  }
  if (uint(0,2)!=0xa101 || u16(2,8)!="Finnigan" || uint(36)!=66)
    stop("RAW header: unsupported format. Check vendor metadata before proceeding.")
  pos <- 1356L + 64L
  fields <- character(14)
  for (i in seq_along(fields)) {
    n <- uint(pos)
    fields[i] <- u16(pos+4,n)
    pos <- pos + 4 + n*2
  }
  embedded <- chartr("\\","/",fields[12])
  stopifnot(identical(basename(embedded),basename(path)),nzchar(fields[10]),nzchar(fields[13]),
            identical(dirname(embedded),chartr("\\","/",fields[13])))
  # ReInject 的显示行号单列，绝不当作仪器运行日志中的进样次序。
  ascii <- as.integer(b[seq(1L,length(b),2L)])
  ascii[ascii < 32L | ascii > 126L] <- 32L
  txt <- intToUtf8(ascii)
  display <- regmatches(txt,regexpr('"DisplayRowNumber":[0-9]+',txt))
  data.table(file=basename(path),raw_version=uint(36),sequence_row=uint(1360),
             display_row=if (length(display)) as.numeric(sub(".*:","",display)) else NA_real_,
             sequence_id=basename(dirname(embedded)),vial=fields[14],
             method_file=basename(chartr("\\","/",fields[10])),
             header_seconds=uint(40,8L)/1e7-11644473600)
}

# 附件中的设计证据单独列出处和指纹。旧说明只用于说明记录层级，不读取旧定量、名单或模型。
design_sequence <- function(samples,raws,culture_record=getOption("review_fix.culture_record",NULL)) {
  stopifnot(length(raws)==nrow(samples),!anyDuplicated(basename(raws)),setequal(samples$file,basename(raws)),
            length(unique(dirname(raws)))==1L)
  paths <- raws[match(samples$file,basename(raws))]
  z <- rbindlist(lapply(paths,design_raw_header))
  stopifnot(identical(z$file,samples$file),
            all(mapply(grepl,samples$instrument,z$file,MoreArgs=list(fixed=TRUE))),
            max(abs((z$header_seconds-min(z$header_seconds))/60-samples$minute))<1e-6)
  z[, header_seconds:=NULL]
  z <- cbind(samples[,.(instrument,sample,group)],z)
  raw_dir <- dirname(paths[1])
  project <- sub("^Raw_file-","",basename(raw_dir))
  qcfile <- file.path(dirname(raw_dir),"result",paste0("Result-",project),"1.data_control","DIA_quality.xls")
  qcreport <- file.path(dirname(raw_dir),"report",paste0("Report-",chartr("_","-",project)),
                        "src","quality_report-DIA","ms_quality.html")
  record <- function(role,path) {
    ok <- file.exists(path) && file.size(path)>0
    data.table(role=role,path=path,status=if (ok) "read" else "unavailable",
               bytes=if (ok) file.size(path) else NA_real_,
               sha256=if (ok) unname(as.character(tools::sha256sum(path))) else NA_character_)
  }
  sources <- rbind(record("supplier_summary",qcfile),record("supplier_qc_report",qcreport))
  if (sources[role=="supplier_summary",status]=="read") {
    tab <- fread(qcfile,sep="\t",encoding="UTF-8")
    stopifnot(all(c("Name","Peptide","Identified protein") %in% names(tab)),nrow(tab[Name=="ALL"])==1L)
    sources[role=="supplier_summary",':='(peptides=tab[Name=="ALL",Peptide],
                  proteins=tab[Name=="ALL",get("Identified protein")],
                  scope="供应商 ALL 汇总鉴定数，不提供跨时段质控针次和漂移读数。")]
  }
  if (sources[role=="supplier_qc_report",status]=="read") {
    text <- paste(readLines(qcreport,warn=FALSE,encoding="UTF-8"),collapse=" ")
    sources[role=="supplier_qc_report",scope:=if (all(vapply(c("肽段的长度分布","RT值分布","Unique肽段数分布"),
          grepl,logical(1),x=text,fixed=TRUE))) "供应商报告描述肽段长度、RT 和独有肽数分布，不能替代逐针 QC 日志。" else "质控报告内容需人工核对。"]
  }
  if (!is.null(culture_record)) {
    cr <- record("culture_summary",culture_record)
    if (cr$status=="read") {
      text <- readLines(culture_record,warn=FALSE,encoding="UTF-8")
      line <- grep("已确认每组 3 份独立培养、独立取样",text,fixed=TRUE)
      cr[,scope:=if (length(line)) paste0("第 ",line[1]," 行记载每组 3 份独立培养、独立取样。未据此填入逐针编号、拆分、配对或批次。") else "说明文件未匹配既有表述，待查原始实验记录。"]
    }
    sources <- rbind(sources,cr,fill=TRUE)
  }
  setattr(z,"design_sources",sources)
  z
}

design_write <- function(x,dest,name) {
  p <- file.path(dest,paste0("design_",name,".tsv"))
  tmp <- paste0(p,".part")
  stopifnot(dir.exists(dest),!file.exists(p),!file.exists(tmp))
  fwrite(x,tmp,sep="\t",na="NA",bom=TRUE)
  stopifnot(file.rename(tmp,p))
}

# 注释字段统一用 NA 表示未核实，未知值不作一个真实批次拟合。
design_unknown <- function(x) {
  is.na(x) | tolower(trimws(as.character(x))) %in% c("","na","unknown","not_documented","not_verified",
                                                    "unverified","pending","待核实","未知","未记录")
}

# 原始实验记录以 instrument 为唯一进样键。culture_id 是独立培养单位，prep_id 为制备物；
# 同一培养物分管或重复进样时重复填写原培养编号。不同组、不同单位的 ID 必须全局唯一。
# pairing 取 paired/unpaired，paired 填 pair_id。unit_source、pairing_source、run_source、qc_ref
# 对应实验记录、配对依据、含重进样的仪器日志和跨时段 QC 记录。injection_order 只从运行日志填入。
design_map <- function(samples,records) {
  cols <- c("instrument","sample","group","file","order_proxy","minute","header_utc")
  stopifnot(is.data.table(samples),all(cols %in% names(samples)),!anyDuplicated(names(samples)),
            !any(vapply(samples[,..cols],function(x) any(design_unknown(x)),logical(1))),
            !anyDuplicated(samples$instrument),!anyDuplicated(samples$sample),!anyDuplicated(samples$file),
            uniqueN(samples$group)==2L,all(is.finite(samples$minute)),!anyDuplicated(samples$minute),
            all(samples$order_proxy==rank(samples$minute)))
  a <- copy(samples)
  if (!is.null(records)) {
    if (!is.data.table(records) || anyDuplicated(names(records)) || !"instrument" %in% names(records) ||
        anyDuplicated(records$instrument) || !setequal(records$instrument,a$instrument))
      stop("Duplicate or unmatched injection keys")
    rec <- records[match(a$instrument,records$instrument)]
    for (nm in intersect(names(rec),names(a))) {
      if (!identical(as.character(a[[nm]]),as.character(rec[[nm]]))) stop("Sample mapping mismatch: ",nm)
    }
    for (nm in setdiff(names(rec),names(a))) set(a,j=nm,value=rec[[nm]])
  }
  for (nm in c("culture_id","prep_id","split_relation","unit_source","pairing","pair_id","pairing_source",
               "prep_batch","run_batch","run_source","qc_ref","sequence_id","vial")) {
    value <- if (nm %in% names(a)) trimws(as.character(a[[nm]])) else rep(NA_character_,nrow(a))
    value[design_unknown(value)] <- NA_character_
    set(a,j=nm,value=value)
  }
  for (nm in c("sequence_row","injection_order","display_row")) {
    if (!(nm %in% names(a))) set(a,j=nm,value=NA_real_)
    orig <- a[[nm]]
    v <- suppressWarnings(as.numeric(as.character(orig)))
    v[design_unknown(orig)] <- NA_real_
    if (any(!design_unknown(orig) & (!is.finite(v) | v<1 | v!=floor(v)))) stop("Invalid order: ",nm)
    set(a,j=nm,value=v)
  }
  if (anyDuplicated(na.omit(a$injection_order))) stop("Duplicate logged order")
  if (anyDuplicated(a[!is.na(sequence_row) & !is.na(sequence_id),.(sequence_id,sequence_row)]))
    stop("Duplicate RAW sequence row, check reinjections against the instrument log")
  if (any(a[!is.na(culture_id),uniqueN(group),by=culture_id]$V1>1L) ||
      any(a[!is.na(prep_id),uniqueN(group),by=prep_id]$V1>1L) ||
      any(a[!is.na(prep_id) & !is.na(culture_id),uniqueN(culture_id),by=prep_id]$V1>1L) ||
      any(a[!is.na(prep_id) & !is.na(prep_batch),uniqueN(prep_batch),by=prep_id]$V1>1L))
    stop("Conflicting culture/preparation mapping")
  if (any(!is.na(a$pairing) & !a$pairing %in% c("paired","unpaired")) ||
      any(!is.na(a$pair_id) & a$pairing=="unpaired",na.rm=TRUE)) stop("Conflicting pairing record")
  setorder(a,order_proxy)
  a
}

# 比较加入组别前后的秩。批次项相互冗余和组别不可估计是不同情况。
design_ranks <- function(a) {
  check <- function(label,terms) {
    missing <- any(vapply(terms,function(nm) anyNA(a[[nm]]),logical(1)))
    if (missing) return(data.table(model=label,status="missing_record"))
    x <- matrix(1,nrow(a),1L)
    for (nm in terms) {
      v <- a[[nm]]
      if (is.numeric(v)) x <- cbind(x,v-mean(v))
      else if (uniqueN(v)>1L) x <- cbind(x,model.matrix(~factor(v))[,-1,drop=FALSE])
    }
    xg <- cbind(x,as.integer(factor(a$group))-1L)
    r <- qr(xg)$rank
    ok <- r>qr(x)$rank
    data.table(model=label,status=if (ok) "estimable" else "inseparable",rank=r,n_col=ncol(xg),
               full_rank=r==ncol(xg),group_estimable=ok,residual_df=nrow(a)-r)
  }
  a <- copy(a)
  if (anyNA(a$sequence_id) || uniqueN(a$sequence_id)!=1L) a[,sequence_row:=NA_real_]
  rbindlist(list(check("group",character()),check("group+minute","minute"),
            check("group+sequence_row","sequence_row"),check("group+injection_order","injection_order"),
            check("group+prep_batch","prep_batch"),check("group+run_batch","run_batch"),
            check("group+prep_batch+run_batch",c("prep_batch","run_batch"))),fill=TRUE)
}

design_order <- function(a) {
  rbindlist(lapply(c("order_proxy","sequence_row","injection_order"),function(nm) {
    v <- a[[nm]]
    # 多个独立序列表的行号不能跨表直接比较。
    if (anyNA(v) || (nm=="sequence_row" && (anyNA(a$sequence_id) || uniqueN(a$sequence_id)!=1L)))
      return(data.table(source=nm,status="unknown",interleaved=NA,switches=NA_integer_,
                        group_order=NA_character_,matches_proxy=NA))
    g <- a$group[order(v)]
    k <- length(rle(g)$lengths)-1L
    data.table(source=nm,status=if (k<2L) "potential_period_confounding" else "overlap",
               interleaved=k>=2L,switches=k,group_order=paste(g,collapse=" | "),
               matches_proxy=identical(order(v),order(a$order_proxy)))
  }))
}

design_check <- function(samples,records=NULL,dest) {
  a <- design_map(samples,records)
  # 同一制备物重复进样应能对应到另一针。二次制备应有同一培养物的另一制备物。
  a[,split_relation:=tolower(split_relation)]
  a[,split_conflict:=!is.na(split_relation) & !split_relation %chin% c("one to one","reinjection","second preparation")]
  a[,prep_n:=.N,by=prep_id]
  a[,culture_preps:=uniqueN(prep_id,na.rm=TRUE),by=culture_id]
  a[split_relation=="reinjection" & (is.na(culture_id)|is.na(prep_id)|prep_n<2L),split_conflict:=TRUE]
  a[split_relation=="second preparation" & (is.na(culture_id)|is.na(prep_id)|culture_preps<2L),split_conflict:=TRUE]
  a[,c("prep_n","culture_preps"):=NULL]
  unit_counts <- a[,.(injections=.N,preparations=if (anyNA(prep_id)) NA_integer_ else uniqueN(prep_id),
                 cultures=if (anyNA(culture_id)) NA_integer_ else uniqueN(culture_id),
                 independent_units=if (any(split_conflict) || anyNA(culture_id) || anyNA(unit_source) || anyNA(prep_id) ||
                                       anyNA(split_relation)) NA_integer_ else uniqueN(culture_id)),
                 by=group]
  # 明确标出缺项，不将未记录的批次当成真实单批。交叉表中保留 0 单元格。
  batches <- rbindlist(lapply(c("prep_batch","run_batch"),function(nm) {
    b <- a[[nm]]
    b[is.na(b)] <- "<unrecorded>"
    z <- as.data.table(table(group=a$group,batch=b))
    setnames(z,3L,"injections")
    z[,kind:=nm]
    z
  }))
  needed <- c(culture_id="培养物编号",prep_id="制备物编号",split_relation="分管或重复进样关系",
              unit_source="培养与取样原始依据",pairing="是否配对",pair_id="配对编号（仅配对时）",
              pairing_source="配对或非配对依据",prep_batch="制备批次",run_batch="上机批次",
              injection_order="实际进样顺序（含重复进样的仪器日志）",run_source="进样和批次依据",
              qc_ref="跨时段质控针、标准品或漂移日志")
  gaps <- rbindlist(lapply(names(needed),function(nm) {
    idx <- is.na(a[[nm]]) & (nm!="pair_id" | (!is.na(a$pairing) & a$pairing=="paired"))
    data.table(field=nm,description=unname(needed[nm]),n_missing=sum(idx),
               affected_instruments=paste(a$instrument[idx],collapse=";"))
  }))
  ord <- design_order(a)
  ranks <- design_ranks(a)
  technical <- anyDuplicated(na.omit(a$culture_id))>0L || anyDuplicated(na.omit(a$prep_id))>0L
  paired <- any(a$pairing=="paired",na.rm=TRUE) || any(!is.na(a$pair_id))
  confounded <- any(ranks$status=="inseparable")
  multi <- uniqueN(a$prep_batch,na.rm=TRUE)>1L || uniqueN(a$run_batch,na.rm=TRUE)>1L
  period <- any(ord$interleaved==FALSE,na.rm=TRUE)
  conflict <- any(ord$matches_proxy==FALSE,na.rm=TRUE)
  gaps_known <- any(gaps$n_missing>0L)
  mode <- if (any(a$split_conflict) || technical || paired || confounded) "blocked" else
          if (gaps_known || period || conflict || multi) "exploratory" else "verified"
  reason <- c(if (any(a$split_conflict)) "重复进样或拆分关系与编号不一致或取值未知，须查原始记录。",
              if (technical) "同培养物或同制备物重复测量，须按独立单位汇总或另拟模型。",
              if (paired) "有配对记录，禁止继续使用非配对模型。",
              if (confounded) "已知批次或协变量与组别效应不可分离，停止独立归因。",
              if (gaps_known) "原始设计或质控记录不全，详见 design_gaps.tsv。",
              if (period) "组别未交错，可能存在时段混杂。组间突变无法与组别分离，未证明发生突变。",
              if (conflict) "不同顺序来源不一致，需核查完整进样日志。",
              if (multi && !confounded) "存在多个批次，需按实际设计评估批次项。",
              "满秩或加入线性时间项均不能排除批次影响。")
  # 缺少原始记录时，未发现冲突不能记成已排除。各个模型的可估性另见 design_ranks。
  status <- data.table(mode=mode,split_conflict=any(a$split_conflict),
                      repeated_unit=if (!technical && anyNA(unit_counts$independent_units)) NA else technical,
                      paired_record=if (!paired && (anyNA(a$pairing) || anyNA(a$pairing_source))) NA else paired,
                      inseparable=if (!confounded && (anyNA(a$prep_batch) || anyNA(a$run_batch))) NA else confounded,
                      period_risk=period,order_conflict=if (all(is.na(ord$matches_proxy[-1L]))) NA else conflict,
                      scope=switch(mode,blocked="停止按进样独立拟合，等候设计处理。",
                         exploratory="仅复算进样层条件性统计，禁止按独立培养物归因。",
                         verified="所需设计字段已齐，仅支持所记录设计下的组间比较。"),
                      reason=paste(reason,collapse=" "))
  design_write(a,dest,"samples")
  design_write(unit_counts,dest,"units")
  design_write(gaps,dest,"gaps")
  design_write(batches,dest,"batches")
  design_write(ranks,dest,"ranks")
  design_write(ord,dest,"order")
  design_write(status,dest,"status")
  sources <- attr(records,"design_sources",exact=TRUE)
  if (!is.null(sources)) design_write(sources,dest,"sources")
  if (mode!="verified") message("Design [",mode,"] ",status$scope," ",status$reason)
  list(mode=mode,status=status,samples=a,units=unit_counts,order=ord,batches=batches,ranks=ranks,gaps=gaps)
}

# 仅用于已明确技术重复关系的汇总示例。先在制备物内平均 log2，再为每个培养物等权合并制备物。
# 保留全缺失，不自动回接 3 对 3 分析，重复数、分母及检验门槛需按实际设计重设。
collapse_design_example <- function(log2_matrix,mapping) {
  stopifnot(is.matrix(log2_matrix),!anyDuplicated(colnames(log2_matrix)),
            setequal(colnames(log2_matrix),mapping$instrument),!anyNA(mapping$culture_id),
            !anyNA(mapping$prep_id),!anyNA(mapping$unit_source))
  means <- function(x,ids) {
    out <- do.call(cbind,lapply(split(seq_along(ids),ids),function(i) rowMeans(x[,i,drop=FALSE],na.rm=TRUE)))
    out[is.nan(out)] <- NA_real_
    out
  }
  by_prep <- means(log2_matrix[,mapping$instrument,drop=FALSE],mapping$prep_id)
  means(by_prep,mapping$culture_id[match(colnames(by_prep),mapping$prep_id)])
}

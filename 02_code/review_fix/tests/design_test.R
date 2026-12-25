# 第 1/2 项。所有输入仅为合成对照，不能证明实际培养物独立。
test_design <- function(dest) {
  base <- file.path(dest,"design_cases")
  stopifnot(dir.exists(dest),dir.create(base,recursive=FALSE))
  # 组别来自记录，样本名称不编码组别或配对。打乱实验记录顺序验证按键匹配。
  make_samples <- function(g) {
    i <- seq_along(g)
    data.table(instrument=paste0("I",i),sample=paste0("S",100-i),group=g,
               file=paste0("run",i,".raw"),minute=(i-1)*30,order_proxy=i,
               header_utc=format(as.POSIXct("2025-01-01",tz="UTC")+(i-1)*1800,
                                 "%Y-%m-%dT%H:%M:%S",tz="UTC"))
  }
  make_records <- function(s) {
    z <- s[,.(instrument,sample,group,file)]
    z[,':='(culture_id=paste0("C",.I),prep_id=paste0("P",.I),
            unit_source="synthetic culture log",split_relation="one to one",
            pairing="unpaired",pairing_source="synthetic protocol",
            prep_batch="B1",run_batch="R1",injection_order=2*.I,
            run_source="synthetic log",qc_ref="synthetic QC")]
    z
  }
  alt <- make_samples(rep(c("G1","G2"),3L))
  sep <- make_samples(rep(c("G1","G2"),each=3L))
  save_case <- function(name,s,z) {
    dir <- file.path(base,name)
    stopifnot(dir.create(dir))
    design_check(s,if (is.null(z)) NULL else z[.N:1L],dir)
  }
  checks <- list()
  check <- function(name,item,ok,observed) {
    checks[[length(checks)+1L]] <<- data.table(case=name,item=item,result=if (isTRUE(ok)) "通过" else "失败",
                                  observation=as.character(observed),input="synthetic")
  }
  u <- save_case("unknown",sep,NULL)
  check("unknown",1L,u$mode=="exploratory" && all(is.na(u$units$independent_units)) &&
          is.na(u$status$repeated_unit) && is.na(u$status$paired_record) && is.na(u$status$inseparable) &&
          all(u$units$injections==3L) && all(u$gaps[field %in% c("culture_id","prep_id","pairing"),n_missing]==6L),
        paste("mode",u$mode,"units",paste(u$units$independent_units,collapse="/")))
  z <- make_records(alt)
  z[c(3,5),':='(culture_id="C1",prep_id=c("P1","P5"),split_relation=c("reinjection","second preparation"))]
  # G1 有三针、两制备物、一培养物；G2 有三针、三培养物。
  tech <- save_case("technical",alt,z)
  check("technical",1L,tech$mode=="blocked" && tech$status$repeated_unit &&
        tech$units[group=="G1",independent_units]==1L && tech$units[group=="G1",preparations]==2L &&
        tech$units[group=="G2",independent_units]==3L,
        paste(tech$mode,"independent G1/G2",paste(tech$units$independent_units,collapse="/")))
  m <- rbind(feature1=c(2,2,4,4,9,6),feature2=c(NA,7,NA,8,NA,9))
  colnames(m) <- alt$instrument
  collapsed <- collapse_design_example(m[,6:1],tech$samples)
  check("technical_means",1L,ncol(collapsed)==4L && collapsed[1,"C1"]==6 && is.na(collapsed[2,"C1"]),
        paste("C1 mean of prep means",collapsed[1,"C1"],"all missing",collapsed[2,"C1"]))
  design_write(as.data.table(m,keep.rownames="feature"),file.path(base,"technical"),"log2_input")
  design_write(as.data.table(collapsed,keep.rownames="feature"),file.path(base,"technical"),"log2_by_culture")
  paired <- make_records(alt)
  paired[,':='(pairing="paired",pair_id=rep(c("T1","T2","T3"),each=2L))]
  pair <- save_case("paired",alt,paired)
  check("paired",1L,pair$mode=="blocked" && pair$status$paired_record,pair$mode)
  time <- save_case("period",sep,make_records(sep))
  check("period",2L,time$mode=="exploratory" && time$status$period_risk && !time$status$inseparable &&
          all(time$order[source %in% c("order_proxy","injection_order"),interleaved]==FALSE) &&
          time$ranks[model=="group+minute",full_rank],
        paste(time$mode,"period risk",time$status$period_risk,"time rank",time$ranks[model=="group+minute",rank]))
  for (nm in c("prep_batch","run_batch")) {
    z <- make_records(alt)
    z[,(nm):=paste0("batch",group)]
    result <- save_case(nm,alt,z)
    check(nm,2L,result$mode=="blocked" && result$status$inseparable && !result$status$period_risk &&
           result$ranks[model==paste0("group+",nm),rank]==2L &&
           result$batches[kind==nm & injections==0L,.N]==2L,
          paste(result$mode,result$ranks[model==paste0("group+",nm),status]))
  }
  # 单个批次项都可估计，合并后才完全混杂。不能只检查各自的交叉表。
  z <- make_records(alt)
  z[,prep_batch:=c("a","a","b","a","b","b")]
  z[,run_batch:=c("r2","r1","r3","r1","r3","r2")]
  both <- save_case("joint",alt,z)
  check("joint",2L,both$mode=="blocked" && both$ranks[model=="group+prep_batch+run_batch",status]=="inseparable" &&
         all(both$ranks[model %in% c("group+prep_batch","group+run_batch"),group_estimable]),
        paste(both$mode,both$ranks[model=="group+prep_batch+run_batch",status]))
  ok <- save_case("interleaved",alt,make_records(alt))
  check("interleaved",2L,ok$mode=="verified" && !ok$status$period_risk && !ok$status$inseparable &&
          identical(ok$samples$instrument,alt$instrument),ok$mode)
  z <- make_records(alt)
  z[,injection_order:=c(1,4,2,5,3,6)]
  diff <- save_case("order_conflict",alt,z)
  check("order_conflict",2L,diff$mode=="exploratory" && diff$status$order_conflict && diff$status$period_risk,
        paste(diff$mode,"order conflict",diff$status$order_conflict))
  for (fault in c("sample_mismatch","duplicated_key","culture_conflict","duplicate_order")) {
    z <- make_records(alt)
    pattern <- switch(fault,
      sample_mismatch={ z[1,sample:="wrong"]; "Sample mapping mismatch" },
      duplicated_key={ z[1,instrument:="I2"]; "Duplicate or unmatched" },
      culture_conflict={ z[1,culture_id:="C2"]; "Conflicting culture" },
      duplicate_order={ z[1,injection_order:=4]; "Duplicate logged order" })
    msg <- tryCatch({design_map(alt,z); ""},error=conditionMessage)
    check(fault,if (fault=="duplicate_order") 2L else 1L,grepl(pattern,msg,fixed=TRUE),msg)
  }
  for(case in c("conflicting_reinjection","no_parent","unknown_split","conflicting_preparation")){
    z <- make_records(alt)
    z[3,split_relation:="reinjection"]
    if(case=="no_parent")z[3,':='(culture_id=NA_character_,prep_id=NA_character_)]
    if(case=="unknown_split")z[3,split_relation:="unspecified split"]
    if(case=="conflicting_preparation")z[3,split_relation:="second preparation"]
    q <- save_case(case,alt,z)
    check(case,1L,q$mode=="blocked" && q$status$split_conflict && is.na(q$units[group=="G1",independent_units]),
         "blocked, units unknown")
  }
  report <- rbindlist(checks)
  design_write(report,dest,"tests")
  print(report)
  stopifnot(all(report$result=="通过"))
  invisible(report)
}

# 公开审阅副本。原脚本写死的项目值用 .review_fixed 占位，未附取值。校验条件保留，缺少私有输入时请仅阅读代码。
# 为隐去结果数，文件名和字段名中含实际计数的部分已换成描述性名称。
# 原图标题中手填的计数改成方括号占位符，坐标轴末端和图内核验中手填的计数也已隐去。
# 图 1 | 全部点、线、标注均由下列 R 代码读取数据后绘出。
# 项目根目录启动。单独复制 figures.R 及以下四张 TSV 到空目录也可重画。
.libPaths(c(file.path(getwd(),"renv/library/windows/R-4.6",R.version$platform),.libPaths()))
library(data.table)
path <- if(file.exists("topic_hits.tsv")) "." else "03_outputs/exports/paper_screen_20261222_fig1A"
read <- function(n) fread(file.path(path,paste0(n,".tsv")),encoding="UTF-8")
v <- read("volcano"); b <- read("topic_hits"); w <- read("walk"); f <- read("focus")
stopifnot(nrow(v)==.review_fixed[["n_tested"]],nrow(b)==.review_fixed[["n_topic"]],all(b$primary),!anyDuplicated(b$gene),
          all(b$low>0 & b$high>0 & b$ratio>0),
          min(log2(b$low)) > -6, max(log2(b$high))<6,
          nrow(f)==2, nrow(w)==.review_fixed[["n_walk"]],all(v$threshold_bh>0))
W <- 180; H <- 247
dark <- "#172E41"; muted <- "#456072"; pale <- "#DDE5EA"; up <- "#B54420"; down <- "#12689A"
teal <- "#007B72"; plum <- "#734B97"
draw <- function(devname="") {
 par(family="Arial",mar=rep(0,4),mai=rep(0,4),xaxs="i",yaxs="i",lend=1,fg=dark)
 plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
 label <- function(x,y,t,size=7,co=dark,align=0,b=1,...)text(x,y,t,cex=size/10,adj=c(align,.5),font=b,col=co,...)
 line <- function(x,y,X,Y,co=pale,lw=.55,style=1)segments(x,y,X,Y,col=co,lwd=lw,lty=style)
 heading <- function(x,y,letter,title) {
   label(x,y,letter,11,b=2);label(x+6,y,title,8.6,b=2)
 }
 heading(2,4,"A","Abundance shifts across [n_tested] protein groups")
 heading(91,4,"B","Actin gene sets across the full ranking")
 label(3,9.4,"Color by TREAT  |  1.5-fold threshold, BH-adjusted P < 0.05",6.5,muted)
 fmt <- function(x)format(x,big.mark=",",trim=TRUE)
 label(3,13.5,paste(fmt(sum(v$primary & v$effect<0)),"lower"),6.6,down,b=2)
 label(44.5,13.5,paste(fmt(sum(!v$primary)),"not selected"),6.6,muted,.5,b=2)
 label(85,13.5,paste(fmt(sum(v$primary & v$effect>0)),"higher"),6.6,up,1,b=2)
 # A | 点高展现相对 0 的双侧 moderated t 原始 P。颜色始终只从 TREAT 判定读取。
 # 将边框先画，横轴和零网格线间预留 1 mm。两条竖线仅供查看幅度，不另设水平阈值。
 vr <- 10; vh <- 15
 stopifnot(all(is.finite(v$zero_p) & v$zero_p>0 & v$zero_p<=1),
    all(v$primary==(v$threshold_bh<0.05)),max(abs(v$effect))<vr,
    max(abs(v$y_new+log10(v$zero_p)))<1e-9, max(v$y_new)<vh,
    all(is.finite(v$effect)), all(v$y_new>=0),
    sum(v$primary & v$effect<0)==.review_fixed[["n_lower"]], sum(v$primary & v$effect>0)==.review_fixed[["n_higher"]])
 vx <- function(x) 49.5+35.5*x/vr
 vy <- function(y) 53-36*y/vh
 ticks <- seq(0,vh,3)
 for(j in ticks){
   line(14,vy(j),85,vy(j),co="#DFE6EA",lw=.50)
   label(12.6,vy(j),j,6.4,muted,1)
 }
 label(4,35.5,"-log10 raw P (moderated t vs. 0)",6.65,align=.5,srt=90)
 ab <- log2(1.5)
 line(vx(c(-ab,ab)),17,vx(c(-ab,ab)),53,"#8294A0",.55,3)
 line(14,54,85,54,muted);line(14,17,14,54,muted)
 ix <- order(v$primary)
 cols <- ifelse(!v$primary,"#778C9A63",ifelse(v$effect>0,"#B54420AB","#12689AAB"))
 points(vx(v$effect[ix]),vy(v$y_new[ix]),pch=16,cex=.246,col=cols[ix])
 tick <- seq(-8,8,4)
 for(j in tick){
   line(vx(j),54,vx(j),54.65,muted)
   label(vx(j),57,j,6.5,muted,.5)
 }
 label(49.5,61.5,"log2 fold change (resistant / sensitive)",7,align=.5)
 # B | 两条曲线使用同一排名。短线标成员，不把前缘设为入选门槛。
 colp <- c(teal,plum)
 fs <- c("Filament organization","Filament binding")
 dx <- function(x)104+73*(x-1)/(max(w$pos)-1)
 dy <- function(y)41-49*y
 stopifnot(max(w$score)<.48,min(w$score)>-.16)
 yt <- c(-.1,0,.2,.4)
 for(j in yt){
   line(104,dy(j),177,dy(j),if(j==0)muted else pale)
   label(102,dy(j),j,6.4,muted,1)
 }
 label(93,33,"Running enrichment score",6.9,align=.5,srt=90)
 for(i in 1:2) {
   a <- w[pathway==f$pathway[i]]
   yy <- 9.4+4.1*(i-1)
   line(93,yy,97,yy,colp[i],1.7)
   label(98,yy,fs[i],6.5,colp[i],b=2)
   label(177,yy,sprintf("NES %.2f  |  BH P %.4f",f$NES[i],f$bh[i]),6.5,muted,1)
   lines(dx(a$pos),dy(a$score),col=colp[i],lwd=1.2)
   xx <- dx(a$pos[a$member]); sy <- 48.5+(i-1)*3.1
   line(xx,sy,xx,sy+2.1,colp[i],.4)
   points(dx(a$pos[a$peak]),dy(a$score[a$peak]),pch=21,bg=colp[i],cex=.78,col="white",lwd=.6)
 }
 line(104,54,177,54,muted)
 rk <- c(1,3000,6000,.review_fixed[["n_ranked"]])
 for(j in rk){
   line(dx(j),54,dx(j),54.65,muted)
   label(dx(j),57,fmt(j),6.5,muted,.5)
 }
 label(104,61.5,"Higher in resistant",6.8,up)
 label(177,61.5,"Lower in resistant",6.8,down,1)
 line(2,65,178,65)
 heading(2,70,"C","All [n_topic] differential representatives in either actin gene set")
 label(178,70,"Ordered by effect size within direction",6.6,muted,1)
 # C | 使用相同的横轴单位，分方向陈列，保留所有名称。
 for(i in 1:2){
   sgn <- c(1,-1)[i]; co <- c(up,down)[i]
   m <- b[sign(effect)==sgn][order(-abs(effect),gene)]
   n <- nrow(m)
   x0 <- if(i==1) 3 else 93
   xx <- function(z)x0+22+49*(z+if(i==1)0 else 6)/6
   yy <- 85.2+3.33*(seq_len(n)-1)
   label(x0,76,paste(c("Higher","Lower")[i],"in resistant cells",sprintf("(n = %d)",n)),7.6,co,b=2)
   label(x0+71,76,"log2 fold change",6.6,muted,1)
   label(x0,80.8,"Gene",6.6,muted,b=2)
   k <- seq(0,6)*sgn
   shade <- yy[seq(1,n,2)]
   rect(x0-.6,shade-1.66,x0+84.4,shade+1.66,border=NA,col="#F2F6F8")
   for(j in k){
     line(xx(j),83.5,xx(j),max(yy)+1.5,pale)
     label(xx(j),80.8,j,6.3,muted,.5)
   }
   label(x0+84,80.8,"Ratio",6.6,muted,1,b=2)
   for(j in seq_len(n)){
     label(x0,yy[j],m$gene[j],6.9)
     label(x0+84,yy[j],sprintf("%.2f",m$ratio[j]),6.7,co,1)
   }
   line(xx(log2(m$low)),yy,xx(log2(m$high)),yy,co,1.05)
   points(xx(m$effect),yy,pch=21,cex=.58,col=co,bg=ifelse(m$strict,co,"white"),lwd=.85)
 }
 line(93,196,177,196)
 label(93,201,"How to read the estimates",7.8,b=2)
 points(95,206,pch=21,cex=.68,col=dark,bg=dark,lwd=.9)
 label(98,206,sprintf("Meets all additional checks (n = %d)",sum(b$strict)),7)
 points(95,211,pch=21,cex=.68,col=dark,bg="white",lwd=.9)
 label(98,211,sprintf("Meets primary criteria only or some checks (n = %d)",sum(!b$strict)),7)
 line(93,216,97,216,dark,1.2)
 label(98,216,"Pointwise 95% interval from the moderated model",6.9)
 label(93,222,"Additional checks",6.8,dark,b=2)
 label(93,226,"Completeness, peptides, scaling, leave-one-out and time.",6.6,muted)
 label(93,232,"Effect scale",6.8,dark,b=2)
 label(93,236,"Log2 units on each side. Ratios are on the original scale.",6.6,muted)
 line(2,241,178,241)
 label(3,244.2,"A2780  /  3 sensitive and 3 resistant samples",6.5,muted)
 label(177,244.2,"TREAT  |  1.5-fold threshold  |  BH-adjusted P < 0.05",6.5,dark,1)
 # 按当前设备的实际坐标输出布局。A/B 是同一行，C 是跨两列的整体。
 if(devname=="pdf"){
  ax <- function(x) grconvertX(x,"user","inches")*72
  ay <- function(y) grconvertY(y,"user","inches")*72
  block <- function(id,l,rt,upper,lower,labx,laby)
   list(id=id,bbox_pt=c(ax(l),ay(lower),ax(rt),ay(upper)),
        panel_label=id,panel_label_anchor_pt=c(ax(labx),ay(laby)))
  stopifnot(abs(ay(54)-ay(17))>100,abs(ax(85)-ax(14))>198)
  if(requireNamespace("jsonlite",quietly=TRUE)){
    layout <- list(schema_version=1,backend="r-base",
      figure=list(width_pt=dev.size("in")[1]*72,height_pt=dev.size("in")[2]*72),
      panels=list(block("A",vx(-10),vx(10),vy(15),54,2,4),
                  block("B",dx(1),dx(max(w$pos)),17,54,91,4),
                  block("C",2,178,74,239,2,70)),
      row_groups=list(c("A","B")))
    jsonlite::write_json(layout,dest("alignment-layout.json"),auto_unbox=TRUE,digits=9,pretty=TRUE)
  }
 }
}
dest <- function(ext) file.path(path,paste0("Figure1.",ext))
ragg::agg_png(dest("png"),width=W,height=H,units="mm",res=360,pointsize=10,bg="white")
draw();invisible(dev.off())
svglite::svglite(dest("svg"),width=W/25.4,height=H/25.4,pointsize=10,fix_text_size=FALSE,bg="white")
draw();invisible(dev.off())
cairo_pdf(dest("pdf"),width=W/25.4,height=H/25.4,pointsize=10,bg="white")
draw("pdf");invisible(dev.off())
# 在本机审核时调用独立的几何检查；它只读取 R 给出的坐标，不参与绘图。
qa <- Sys.getenv("A2780_QA_SCRIPT_DIR")
if(nzchar(qa)){
 audit <- file.path(qa,"audit_panel_alignment.py")
 stopifnot(file.exists(audit),file.exists(dest("alignment-layout.json")))
 status <- system2("python",c("-s",shQuote(audit),shQuote(dest("alignment-layout.json")),
   "--json-out",shQuote(dest("alignment.json")),"--strict"))
 stopifnot(status==0)
}
cat("PASS | 3 figures written\n")

# Run from any directory: Rscript --vanilla draw_Fig4.R
# The four CSVs beside this script are the only plot inputs. Text in the PPT
# is positioned from the same manifest as the text in the R figure.
options(stringsAsFactors=FALSE, digits=15)
if(.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.utf8"))
argv <- commandArgs(FALSE)
src <- grep("^--file=",argv,value=TRUE)
if(length(src)) setwd(dirname(sub("^--file=","",src[1])))
suppressPackageStartupMessages(library(grid))
take <- function(file) read.csv(file,fileEncoding="UTF-8-BOM")
a <- take("Fig4a_throughput.csv")
b <- take("Fig4b_total_time.csv")
cc <- take("Fig4c_stage_calls.csv")
d <- take("Fig4d_single_pairs.csv")
limits <- c(1,2,4,8,16)
keys <- c("B","Exit","Bisection","C")
stopifnot(all(table(a$method,a$size)==1),all(a$n==83),nrow(a)==20,
          all(a$same==ifelse(a$method=="B",11,40)), all(a$dense_n==40), all(a$dense_fp==1),
          all(b$size==limits), all(cc$size==limits), all(cc$query_rows==1688), all(cc$extra_query_rows==360),
          all(abs(b$saved_pct-100*(1-b$exit_total_s/b$dense_total_s))<1e-7),
          all(cc$first_predict_calls+cc$second_predict_calls==cc$actual_predict_calls),
          nrow(d)==83, !anyDuplicated(d$record_id), all(abs(d$saved_s-d$dense_s+d$exit_s)<1e-7),
          all(table(d$triggered)==c(43,40)), sum(d$saved_s<0)==7)
W <- 482; H <- 354  # PostScript points. Nominal reproduction width 170 mm.
L <- file.path("layers")
dir.create(L,showWarnings=FALSE)
font <- "Arial"
k <- "#000000"; muted <- "#DCE4EB"; stage <- "#C5D7E8"
col <- c(B="#8EB4E3",Exit="#F79646",Bisection="#0072BD",C="#558ED5")
border <- c(B="#699ACF",Exit="#BC5818",Bisection="#0072BD",C="#376DAC")
ln <- c(B="53",Exit="solid",Bisection="5323",C="solid")
widths <- c(B=1.25,Exit=1.85,Bisection=1.20,C=1.20)
x0 <- y0 <- 0; sources <- list(); labels <- list()
xx <- function(x) unit(x-x0,"bigpts")
yy <- function(y) unit(1,"npc")-unit(y-y0,"bigpts")
size <- function(v) unit(v,"bigpts")
gp <- function(ink,w=0.65,style=1,fill=NA) gpar(col=ink,lwd=w*4/3,lty=style,
                                    lineend="butt",linejoin="round",fill=fill)
seg <- function(x,y,u,v,ink=k,w=.65,ls=1) grid.segments(xx(x),yy(y),xx(u),yy(v),gp=gp(ink,w,ls))
path <- function(x,y,ink,w,ls=1) grid.lines(xx(x),yy(y),gp=gp(ink,w,ls))
rect <- function(x,y,w,h,fill) grid.rect(xx(x),yy(y),width=size(w),height=size(h),
                                        just=c("left","top"),gp=gpar(fill=fill,col=NA))
disk <- function(x,y,r,fill,ink=NA,w=.45) grid.circle(xx(x),yy(y),r=size(r),gp=gp(ink,w,fill=fill))
polygon <- function(x,y,ink,w,fill) grid.polygon(xx(x),yy(y),gp=gp(ink,w,fill=fill))
mark <- function(x,y,id,scale=1){
 z <- 2.4*scale
 if(id=="Exit") disk(x,y,z,col[id],border[id],.52)
 if(id=="B") rectMarker(x,y,.91*z,border[id],"#FFFFFF")
 if(id=="Bisection") polygon(x+z*c(0,1.12,-1.12),y+z*c(-1.18,.91,.91),col[id],1.02,"#FFFFFF")
 if(id=="C") polygon(x+z*c(0,1.12,0,-1.12),y+z*c(-1.12,0,1.12,0),border[id],.50,col[id])
}
rectMarker <- function(x,y,z,ink,fill) grid.rect(xx(x),yy(y),size(2*z),size(2*z),gp=gp(ink,1.05,fill=fill))
add <- function(id,x,y,w,h,draw,alt){
 sources[[id]] <<- list(id=id,x=x,y=y,w=w,h=h,draw=draw,alt=alt)
}
lab <- function(id,x,y,t,pt=8.2,rot=0,align="center",box=NA){
 labels[[id]] <<- list(id=id,x=x,y=y,t=as.character(t),pt=pt,rot=rot,align=align,box=box)
}
axisY <- function(id,x,ticks,tpos,title,labelx,cy,dec=FALSE){
 for(i in seq_along(ticks)){
   ss <- if(dec) sprintf("%.1f",ticks[i]) else as.character(ticks[i])
   lab(paste0(id,"-ytick-",i),x-5,tpos[i],sub("^-","\u2212",ss),align="right")
 }
 lab(paste0(id,"-ylabel"),labelx,cy,title,9,90)
}
baseaxes <- function(x1,x2,top,bottom,xt,yt,gridY=TRUE){
 if(gridY) {g <- yt[abs(yt-bottom)>.1];seg(x1,g,x2,g,muted,.52)}
 seg(x1,top,x1,bottom,k,.70);seg(x1-.35,bottom,x2,bottom,k,.70)
 if(length(xt)) seg(xt,bottom,xt,bottom+2.7)
 seg(x1-2.7,yt,x1,yt)
}
## A shared key (one independent R graphic per symbol).
key_names <- c("16 anchors","Exit-guided","Bisection","Dense")
for(i in 1:4)local({
 j <- i; id <- keys[j]; x <- c(67,167,269,361)[j]; y <- 9.4
 add(paste0("key_",id),x-1,y-4,24,8,function(){
    seg(x,y,x+22,y,col[id],widths[id],ln[id])
    mark(x+11,y,id,1.04)
 },paste(key_names[j],if(id %in% c("Exit","C"))"in panels a and b." else "in panel a."))
 lab(paste0("key-",id),x+27,y,key_names[j],8.7,align="left")
})
for(i in 1:4) lab(paste0("panel-",letters[i]),c(6.5,249,6.5,249)[i],c(28,28,194,194)[i],letters[i],11)
left <- 38; right <- 230; xs <- seq(55,213,length.out=5)
top1 <- 34; bot1 <- 157; top2 <- 201; bot2 <- 324
titlex <- "Batch limit (sweeps)"
for(id in c("a","c")) {
 bot <- if(id=="a") bot1 else bot2
 for(i in 1:5) lab(paste0(id,"-xtick-",i),xs[i],bot+9,limits[i])
 lab(paste0(id,"-xlabel"),mean(xs),bot+22,titlex,9)
}
## a -- Throughput, warm. Light dots show individual repeats, not confidence limits.
ya <- function(rate) bot1-(bot1-top1)*rate/6
axisY("a",left,0:6,ya(0:6),"Throughput (sweeps/s)",9,95.5)
add("a_axes",34,32,198,130,function(){
 baseaxes(left,right,top1,bot1,xs,ya(0:6))
},"Warm throughput, in sweeps per second, at five batch limits.")
for(id0 in c("B","C","Bisection","Exit"))local({
 id <- id0
 vals <- a[a$method==id,]; vals <- vals[match(limits,vals$size),]
 # Horizontal offsets separate nearly equal values on the categorical x axis.
 tx <- xs+switch(id,Bisection=-4.35,C=4.35,0)
 ty <- ya(vals$records_per_second)
 add(paste0("a_",id),39,32,191,125,function(){
   path(tx,ty,col[id],widths[id],ln[id])
   for(i in 1:5){
     ry <- ya(as.numeric(vals[i,13:15]))
     off <- if(id=="Bisection") c(-8.9,-6.4,-3.9) else if(id=="C") c(3.9,6.4,8.9) else c(-6.85,-4.35,4.6)
     disk(tx[i]+off,ry,1.04,adjustcolor(border[id],alpha.f=.64),"#FFFFFF",.32)
     mark(tx[i],ty[i],id,if(id=="Exit") 1.1 else .99)
   }
 },paste(key_names[match(id,keys)],"throughput at batch limits 1, 2, 4, 8 and 16."))
})
## b -- Total time including one fit per fold, same five folds at every limit.
bl <- 283; br <- 432; bx <- function(t) bl+(br-bl)*t/235
by <- seq(49,145,length.out=5); bt <- seq(0,200,50)
axisY("b",bl,limits,by,titlex,254,97)
for(i in seq_along(bt)) lab(paste0("b-xtick-",i),bx(bt[i]),bot1+9,bt[i])
lab("b-xlabel",mean(c(bl,br)),bot1+22,"Total time for 83 sweeps (s)",9)
lab("b-saving-heading",454.6,29.5,"Time saved",8.15)
for(i in 1:5) lab(paste0("b-saving-",i),454.6,by[i],sprintf("%.1f%%",b$saved_pct[i]),8.8)
add("b_axes",279,33,156,129,function(){
 seg(bx(bt[-1]),37,bx(bt[-1]),bot1,muted,.52)
 baseaxes(bl,br,37,bot1,bx(bt),by,FALSE)
},"Time for all 83 sweeps, including each fold's context fit.")
add("b_paired",282,37,152,118,function(){
 seg(bx(b$exit_total_s),by,bx(b$dense_total_s),by,"#ABBCCD",1.6)
 for(i in 1:5){
   mark(bx(b$exit_total_s[i]),by[i],"Exit",1.34)
   mark(bx(b$dense_total_s[i]),by[i],"C",1.30)
 }
},"Orange circles show exit-guided times. Blue diamonds show dense times at the same limit.")
## c -- Call counts. Each run used identical query positions. Runs are never summed.
yc <- function(x) bot2-x*(bot2-top2)/140
ct <- seq(0,120,30)
axisY("c",left,ct,yc(ct),"Model calls",9,262.5)
add("c_axes",34,199,198,130,function(){
 baseaxes(left,right,top2,bot2,xs,yc(ct))
},"Number of calls to the predictor, summed across five folds.")
add("c_first",39,201,190,123,function(){
 y <- yc(cc$first_predict_calls)
 rect(xs-10,y,20,bot2-y-.36,stage)
},"First-round anchor calls for the five batch limits.")
add("c_second",39,201,190,123,function(){
 y <- yc(cc$actual_predict_calls)
 rect(xs-10,y,20,yc(cc$first_predict_calls)-y-.55,col["Exit"])
},"Supplementary calls in the second round.")
for(i in 1:5) lab(paste0("c-total-",i),xs[i],yc(cc$actual_predict_calls[i])-6.65,cc$actual_predict_calls[i],8.4)
for(i in 1:2)local({
 j <- i; cy <- c(211,224)[j]; nm <- c("Anchors","Refinement")[j]
 add(paste0("c_key_",j),159,cy-3.5,11,7,function(){
   rect(159,cy-3.5,11,7,c(stage,col["Exit"])[j])
 },paste(nm,"stage."))
 lab(paste0("c-key-",j),174,cy,nm,8.25,align="left")
})
## d -- Swarm placement in physical coordinates. Only the x values are moved.
dl <- 283; dr <- 477; dc <- c(331.5,428.5)
yd <- function(x) bot2-(bot2-top2)*(x+.5)/2.2
dt <- seq(-.5,1.5,.5)
axisY("d",dl,dt,yd(dt),"Time saved per sweep (s)",254,262.5,TRUE)
add("d_axes",279,200,201,130,function(){
 baseaxes(dl,dr,top2,bot2,numeric(),yd(dt))
 seg(dl,yd(0),dr,yd(0),"#495967",.85,"43")
},"Values below zero indicate slower refinement on that sweep.")
swarm <- function(y,dist){
 n <- length(y); loc <- rep(NA_real_,n)
 for(i in order(y)){
  j <- which(!is.na(loc) & abs(y-y[i])<dist)
  if(!length(j)) {loc[i] <- 0;next}
  delta <- sqrt(pmax(0,dist^2-(y[j]-y[i])^2))
  cand <- c(0,loc[j]-delta,loc[j]+delta)
  cand <- cand[order(abs(cand),cand*(-1)^i)]
  ok <- vapply(cand,function(u) all((u-loc[j])^2+(y[i]-y[j])^2 >= dist^2-1e-6),logical(1))
  loc[i] <- cand[which(ok)[1]]
 }
 stopifnot(min(stats::dist(cbind(loc,y)))>=dist-1e-4)
 loc
}
sw <- list()
for(i in 1:2)local({
 j <- i; g <- d[d$triggered==j-1,]; vx <- g$saved_s; qq <- unname(quantile(vx,c(.25,.5,.75)))
 sy <- yd(vx); sx <- swarm(sy,if(j==1) 4.68 else 5.12)
 sx <- sx-mean(range(sx))+dc[j]-7
 sumx <- max(sx)+9
 stopifnot(min(sx)>dc[j]-44,max(sx)<dc[j]+31)
 sw[[j]] <<- cbind(g,x_plot=sx,y_plot=sy)
 name <- c("Not triggered","Triggered")[j]
 lab(paste0("d-group-",j),dc[j],bot2+9,name,8.6)
 lab(paste0("d-n-",j),dc[j],bot2+21,paste("n =",length(vx)),8.2)
 add(paste0("d_group_",j),dc[j]-46,200,92,124,function(){
   if(j==1) disk(sx,sy,1.88,col["C"],border["C"],.32)
   if(j==2) for(l in seq_along(sx)) polygon(sx[l]+c(0,2.20,0,-2.20),sy[l]+c(-2.20,0,2.20,0),border["Exit"],.34,col["Exit"])
   seg(sumx,yd(qq[1]),sumx,yd(qq[3]),k,1.0)
   seg(sumx-4.4,yd(qq[2]),sumx+4.4,yd(qq[2]),k,1.85)
 },sprintf("%s. %d of %d faster. Median saving %.2f s.",name,sum(vx>0),length(vx),qq[2]))
})
# R renders the data layers both in the full print figure and in the editable PPT.
paint <- function(){
 grid.newpage()
 for(el in sources) el$draw()
 for(n in names(labels)){
  z <- labels[[n]]
  tg <- textGrob(z$t,xx(z$x),yy(z$y),just=c(z$align,"centre"),rot=z$rot,
                gp=gpar(fontfamily=font,fontface=2,fontsize=z$pt,col=k))
  grid.draw(tg)
  if(is.na(z$box)) labels[[n]]$box <<- max(8,convertWidth(if(z$rot==0) grobWidth(tg) else grobHeight(tg),"bigpts",valueOnly=TRUE)+3)
 }
}
cairo_pdf("../Fig4.pdf",width=W/72,height=H/72,bg="white",family=font)
paint();invisible(dev.off())
for(res in c(600,216)){
 ragg::agg_png(if(res==600)"../Fig4_600dpi.png" else "../Preview.png",
               width=W/72,height=H/72,units="in",res=res,background="white")
 paint();invisible(dev.off())
}
write.csv(do.call(rbind,sw),file.path(L,"scatter_check.csv"),row.names=FALSE)
for(el in sources){
 x0 <- el$x; y0 <- el$y
 for(ext in c("svg","png")){
  f <- file.path(L,paste0(el$id,".",ext))
  if(ext=="svg") svglite::svglite(f,width=el$w/72,height=el$h/72,bg="transparent",standalone=TRUE)
  if(ext=="png") ragg::agg_png(f,width=el$w/72,height=el$h/72,units="in",res=600,background="transparent")
  grid.newpage();el$draw();invisible(dev.off())
 }
}
jsonlite::write_json(list(w=W,h=H,labels=unname(labels),
 parts=unname(lapply(sources,function(o)o[setdiff(names(o),"draw")]))),
 file.path(L,"layout.json"),auto_unbox=TRUE,digits=8,pretty=TRUE)
cat("Complete:",length(sources),"R graphics,",length(labels),"native labels.\n")

options(stringsAsFactors=FALSE)
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.utf8"))
argv=grep("^--file=",commandArgs(),value=TRUE)
if(length(argv))setwd(dirname(sub("^--file=","",argv[1])))
library(grid)
take=function(x)read.csv(paste0(x,".csv"))
a=take("a_agreement");b=take("b_savings");cc=take("c_threshold");d=take("d_pair30")
d$anchor=as.logical(d$anchor);d$extra=as.logical(d$extra)
stopifnot(sum(d$anchor)==3,sum(d$extra)==9)
stopifnot(identical(a$setting,b$setting),all(a$dense[1:6]==a$refined[1:6]),a$dense[7]==0)
W=482;H=336
blue='#0072BD';light='#8EB4E3';orange='#F79646';peach='#FFE2C0';gray='#E3E8ED';ink='#000000'
layers='layers'
dir.create(layers,showWarnings=FALSE)
labels=list()
parts=list()
part=function(id,x,y,w,h,alt)parts[[id]]<<-list(id=id,x=x,y=y,w=w,h=h,alt=alt)
part("a-key",26,3,125,12,"Matches shared with interpolation and matches unique to refinement")
part("a-axis",89,20,156,140,"Number of matched dense exits")
part("a-shared",89,22,156,110,"Dense exits also matched by linear interpolation")
part("a-extra",89,22,156,110,"Additional matches after refinement")
part("b-key",309,4,97,10,"Warm and total savings")
part("b-axis",297,20,178,140,"Time saved relative to dense querying")
part("b-lines",297,24,168,124,"Each pair compares two timing scopes for the same model")
part("b-warm",297,24,168,124,"Warm inference savings")
part("b-total",297,24,168,124,"Savings including fitting once per fold")
part("c-key",78,192,68,10,"P70 and P40")
part("c-axis",37,212,195,100,"Agreement rate at three thresholds")
part("c-P70",37,212,195,98,"P70 threshold results")
part("c-P40",37,212,195,98,"P40 threshold results")
part("d-key",290,192,149,10,"Dense prediction, refinement and anchors")
part("d-bracket",297,212,178,97,"Interval selected for refinement")
part("d-axis",297,212,178,100,"Sample index and predicted current")
part("d-dense",297,212,178,97,"Dense prediction with a brief crossing at 357 to 359")
part("d-refined",297,212,178,97,"Refined prediction with the first exit at sample 371")
part("d-anchors",297,212,178,97,"First-round anchors at 351, 361 and 371")
render=function(only=NULL,collect=FALSE){
 full=is.null(only)
 active=function(key) full || identical(only,key)
 area=if(full)list(x=0,y=0,w=W,h=H) else parts[[only]]

 grid.newpage()
 pushViewport(viewport(xscale=c(area$x,area$x+area$w),yscale=c(area$y+area$h,area$y)))
 u=function(x)unit(x,'native')
 txt=function(x,y,t,s=8,j='centre',rot=0){
  if(!full)return(invisible(NULL))
  n=max(length(x),length(y),length(t))
  for(i in seq_len(n)){
   a=rep(x,length.out=n)[i];b=rep(y,length.out=n)[i]
   lab=as.character(rep(t,length.out=n)[i])
   g=textGrob(lab,u(a),u(b),just=c(j,'centre'),rot=rot,gp=gpar(fontfamily='Arial',fontface=2,fontsize=s,col=ink))
   grid.rect(grobX(g,'west')-unit(if(rot==90)2.3 else 1.2,'bigpts'),grobY(g,'south')-unit(2,'bigpts'),width=grobWidth(g)+unit(if(rot==90)4.6 else 2.4,'bigpts'),height=grobHeight(g)+unit(4,'bigpts'),just=c('left','bottom'),gp=gpar(col=NA,fill='white'))
   grid.draw(g)
   if(collect){
    panel=if(b<185)if(a>=264)'b' else 'a' else if(a>=242)'d' else 'c'
    id=if(s==11)paste0('panel-',lab) else sprintf('%s-text-%02d',panel,length(labels)+1)
    span=convertWidth(if(rot==0)grobWidth(g) else grobHeight(g),'bigpts',valueOnly=TRUE)
    labels[[id]]<<-list(id=id,t=lab,x=a,y=b,pt=s,rot=rot,align=if(j=='centre')'center' else j,box=max(8,span+if(s==11)3 else if(s==9)5 else 2.3))
   }
  }
 }
 line=function(x,y,X,Y,col=ink,w=.85,lty=1)grid.segments(u(x),u(y),u(X),u(Y),gp=gpar(col=col,lwd=w,lty=lty,lineend='butt'))
 box=function(x,y,X,Y,col,border=NA)grid.rect(u((x+X)/2),u((y+Y)/2),u(X-x),u(Y-y),gp=gpar(col=border,fill=col,lwd=.6))
 dot=function(x,y,col,stroke=col,r=2.5)grid.circle(u(x),u(y),r=unit(r,'bigpts'),gp=gpar(fill=col,col=stroke,lwd=.85))
 legend=function(x,y,col,t){box(x,y-3.2,x+9,y+3.2,col);txt(x+13,y,t,8,'left')}
 ax=function(l,r,y,T,L,lab){
  line(l,y,r,y);line(T,y,T,y+3)
  txt(T,y+10,L); txt((l+r)/2,y+23,lab,9)
 }
 reg=list()
 frame=function(id,l,r,t,bt,ix,iy){
  pushViewport(viewport(x=u(l),y=u(bt),width=unit(r-l,'bigpts'),height=unit(bt-t,'bigpts'),just=c('left','bottom')))
  lo=deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=T)
  hi=deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=T)
  reg[[id]]<<-list(id=id,bbox_pt=c(lo$x,lo$y,hi$x,hi$y)*72,grid_id=paste0('row',iy),row_start=iy,row_stop=iy+1,col_start=ix,col_stop=ix+1)
  popViewport()
 }
 # Matched indices, with a shared row axis for both upper panels.
 L=91;R=243;U=299;V=473;top=22;bot=154
 frame('a',L,R,top,bot,0,0);frame('b',U,V,top,bot,1,0)
 txt(6,8,'a',11);txt(267,8,'b',11)
 if(active('a-key'))legend(28,9,blue,'Linear and exit-guided');if(active('a-key'))legend(138,9,orange,'Exit-guided only')
 if(active('b-key'))dot(313,9,'white',blue,2.7);txt(320,9,'Warm inference',8,'left')
 if(active('b-key'))dot(401,9,orange,'#B15813',2.7);txt(408,9,'Including fit',8,'left')
 A=function(x)L+(R-L)*x/40
 B=function(x)U+(V-U)*x/100
 ay=c(30,48,66,87,105,123,141)
 if(active('a-axis'))line(L,top,L,bot,gray)
 if(active('b-axis'))line(B(0:4*25),top,B(0:4*25),bot,gray)
 for(i in 1:7){
  y=ay[i];txt(3,y,substr(a$setting[i],1,3),8,'left')
  txt(26,y,substring(a$setting[i],7),8,'left')
  if(a$dense[i]>0){
   if(active('a-shared'))box(L,y-4.6,A(a$linear[i]),y+4.6,blue)
   if(active('a-extra'))box(A(a$linear[i]),y-4.6,A(a$refined[i]),y+4.6,orange)
   txt(A(a$refined[i])+4,y,sprintf('%d/%d',a$refined[i],a$dense[i]),8,'left')
  }else{txt(L+5,y,'No dense exits',8,'left')}
  x=B(b$total_pct[i]);xx=B(b$warm_pct[i])
  if(active('b-lines'))line(if (b$total_pct[i]>20)x else x+19,y,xx,y,'#AABAC7',1.7)
  if(active('b-warm'))dot(xx,y,'white',blue,2.9);if(active('b-total'))dot(x,y,orange,'#B15813',2.9)
  if(b$total_pct[i]>20)txt(x-6,y,sprintf('%.1f',b$total_pct[i]),8,'right') else txt(x+6,y,sprintf('%.1f',b$total_pct[i]),8,'left')
 }
 if(active('a-axis'))ax(L,R,bot,A(0:4*10),0:4*10,'Dense exit indices matched (n)')
 if(active('b-axis'))ax(U,V,bot,B(0:4*25),0:4*25,'Time saved vs dense (%)')
 # Threshold sweep
 txt(6,197,'c',11);txt(267,197,'d',11)
 if(active('c-key'))legend(81,197,blue,'P70');if(active('c-key'))legend(134,197,light,'P40')
 l=39;r=230;bt=307;t=214
 frame('c',l,r,t,bt,0,1)
 y=function(v)bt-(bt-t)*v/116
 xt=l+(r-l)*(1:3-.5)/3
 if(active('c-axis'))line(l,y(0:3*25),r,y(0:3*25),gray)
 for(i in 1:6){
  x=xt[(i-1)%%3+1]+if(i<=3)-13.8 else 13.8
  if(active(if(i<=3)'c-P70' else 'c-P40'))box(x-10.5,y(cc$percent[i]),x+10.5,bt,if(i<=3)blue else light)
  txt(x,y(cc$percent[i])-6.8,paste0(cc$matches[i],'/',cc$n[i]),8)
 }
 if(active('c-axis'))line(l,bt,l,y(110));txt(l-5,y(0:4*25),0:4*25,8,'right')
 txt(7,(bt+t)/2,'Dense matches (%)',9,rot=90)
 if(active('c-axis'))ax(l,r,bt,xt,cc$tau[1:3],'Plateau threshold (\u03bcA)')
 # Dense and two-stage predictions in the first two intervals
 l=299;r=473;frame('d',l,r,t,bt,1,1)
 if(active('d-key'))line(292,197,306,197,blue,1.7);txt(310,197,'Dense',8,'left')
 if(active('d-key'))line(c(348,357),197,c(354,363),197,'#DC6E16',1.9);txt(367,197,'Exit-guided',8,'left')
 if(active('d-key'))dot(433,197,'white',ink,2.4);txt(439,197,'Anchor',8,'left')
 X=function(v)l+4+(r-l-8)*(v-351)/20
 Y=function(v)bt-(bt-t)*(v+1154)/7.6
 if(active('d-bracket'))box(X(361),t,X(371),bt,'#FFF2E4')
 ty=c(-1154,-1152,-1149.54,-1148)
 if(active('d-axis'))line(l,Y(ty),r,Y(ty),gray)
 if(active('d-axis'))line(l,Y(-1149.54),r,Y(-1149.54),'#4F6272',1,2)
 txt(l-4,Y(ty),sub('-','\u2212',as.character(ty)),8,'right')
 txt(252,(bt+t)/2,'Current (\u03bcA)',9,rot=90)
 x=X(d$sample_index);dy=Y(d$Dense);ey=Y(d$Exit_high)
 if(active('d-dense'))grid.lines(u(x),u(dy),gp=gpar(col=blue,lwd=1.7))
 if(active('d-refined'))grid.lines(u(x),u(ey),gp=gpar(col='#DC6E16',lwd=1.7,lty='42'))
 if(active('d-refined'))dot(x[d$extra],ey[d$extra],orange,'#B15813',1.9)
 q=d$sample_index%in%c(357,358,359)
 if(active('d-dense'))dot(x[q],dy[q],blue,blue,1.8)
 if(active('d-anchors'))dot(x[d$anchor],ey[d$anchor],'white',ink,2.7)
 if(active('d-axis'))line(l,t,l,bt)
 if(active('d-axis'))ax(l,r,bt,X(c(351,357,361,367,371)),c(351,357,361,367,371),'Sample index')
 popViewport()
 if(collect) jsonlite::write_json(list(schema_version=1L,backend='R grid',figure=list(width_pt=W,height_pt=H),panels=unname(reg),column_groups=list(c('b','d'))), file.path(layers,'alignment.json'),auto_unbox=TRUE,digits=9,pretty=TRUE)
}
stopifnot(all(abs(b$total_pct-100*(1-b$exit_total_s/b$dense_total_s))<1e-6), all(abs(b$warm_pct-100*(1-b$exit_warm_s/b$dense_warm_s))<1e-6),all(abs(cc$percent-100*cc$matches/cc$n)<1e-6))
cairo_pdf('../Fig5.pdf',width=W/72,height=H/72,family='Arial',bg='white')
render(collect=TRUE);invisible(dev.off())
for(res in c(600,216)){
 ragg::agg_png(if(res==600)'../Fig5_600dpi.png' else '../Preview.png',width=W/72,height=H/72,units='in',res=res,background='white')
 render(); invisible(dev.off())
}
for(p in parts){
 for(ext in c('png','svg')){
  f=file.path(layers,paste0(p$id,'.',ext))
  if(ext=='png')ragg::agg_png(f,width=p$w/72,height=p$h/72,units='in',res=600,background='transparent')
  if(ext=='svg')svglite::svglite(f,width=p$w/72,height=p$h/72,bg='transparent',standalone=TRUE)
  render(p$id);invisible(dev.off())
 }
}
jsonlite::write_json(list(w=W,h=H,labels=unname(labels),parts=unname(parts)),file.path(layers,'layout.json'),auto_unbox=TRUE,digits=8,pretty=TRUE)
cat(length(labels),"labels",length(parts),"data layers\n")

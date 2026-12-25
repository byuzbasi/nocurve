# Rebuild both figures from the archived measurements and fitted curves.
dst <- dest
curves <- read.csv(file.path(data,"simulation","mean_curves.csv"))
pulse <- read.csv(file.path(data,"pulse","predictions.csv"))
raman <- read.csv(file.path(data,"raman","illustration.csv"))
options(digits=7)
keys <- c("RAW","NOC","EB0","SMASH4","PS","AP","SS","KERNEL","SG","WH")
labs <- c("RAW","NOC","EB0","SMASH4","PS","AP","SS","Kernel","SG","WH")
# Only the fitted traces and their legend keys carry color.
colors <- c("#204C88","#B02820","#547531","#754993","#157F80","#AB7517","#7C503C","#212121","#486A70","#C16436")
patterns <- c("solid","43","13","4212","63","6222","23","8222","3321","16")
ink <- tick <- "black"
axisCol <- "#303030"; inputCol <- "#CCCCCC"; truthCol <- "#A8A8A8"
stopifnot(nrow(curves)==1024L,all(table(curves$family,curves$j)==256L),
          nrow(raman)==800L,nrow(pulse)==267L, identical(raman$channel,1:800),identical(pulse$j,1:267))
for(d in list(curves,raman,pulse))stopifnot(all(is.finite(as.matrix(d[keys]))))
stopifnot(all(diff(raman$raman_shift)>0),all(diff(pulse$ps)>0),dir.exists(dst))
W <- 442
new_page <- function(id,H) {
  fn <- file.path(dst,paste0(id,".eps"))
  stopifnot(!file.exists(fn))
  postscript(fn,width=W/72,height=H/72,horizontal=FALSE,onefile=FALSE,
             paper="special",family="Times",pointsize=10,useKerning=TRUE,colormodel="rgb")
  par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,lend="round",ljoin="round",fg=ink)
  plot.new(); plot.window(c(0,W),c(H,0))
}
label <- function(x,y,txt,size=8,col=tick,face=1,h=.5,rot=0)
  text(x,y,txt,cex=size/10,col=col,font=face,adj=c(h,.5),srt=rot)
rule <- function(x,y,x1,y1,col=axisCol,w=.65,type=1)
  segments(x,y,x1,y1,col=col,lwd=w,lty=type,lend="butt")
fmt <- function(x) ifelse(x==0,"0",format(x,trim=TRUE,scientific=FALSE))
mapval <- function(x,domain,low,high) low+(x-domain[1])/diff(domain)*(high-low)
axes <- function(L,T,B,width,xlim,ylim,yt,xt,showx=TRUE,zeroline=FALSE,ytxt=fmt(yt),xtxt=fmt(xt),small=FALSE) {
  xx <- function(x) mapval(x,xlim,L,L+width)
  yy <- function(y) mapval(y,ylim,B,T)
  if(zeroline)rule(L,yy(0),L+width,yy(0),"#A8A8A8",.65,"32")
  rule(L,T,L,B,axisCol,.75); rule(L,B,L+width,B,axisCol,.75)
  rule(L-2.2,yy(yt),L,yy(yt),axisCol,.7)
  rule(xx(xt),B,xx(xt),B+2,axisCol,.7)
  label(L-if(small)3.6 else 4.5,yy(yt),ytxt,if(small)7.8 else 8.6,h=1)
  if(showx) label(xx(xt),B+if(small)7.6 else 9,xtxt,if(small)7.8 else 8.6)
  trace <- function(x,y,col,w=1.25,type=1) {
    stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),
              min(x)>=xlim[1],max(x)<=xlim[2],min(y)>=ylim[1],max(y)<=ylim[2])
    lines(xx(x),yy(y),col=col,lwd=w,lty=type)
  }
  list(xx=xx,yy=yy,trace=trace)
}
# The top key and line conventions stay identical in both figures.
lineW <- c(1.64,1.74,1.13,1.07,1.12,1.08,1.10,1.18,1.12,1.18)
draw_key <- function(sim) {
  nm <- c(if(sim)"Truth" else "Input",labs); sz <- 8.4
  ww <- strwidth(nm,cex=sz/10)
  sw <- c(10,11,12,10,12,12,12,10,12,13,12); gap <- 2.3
  space <- (W-8-sum(ww+sw+gap))/(length(nm)-1)
  stopifnot(space>1.65)
  left <- c(4,4+cumsum(ww+sw+gap+space)[-length(nm)])
  for(i in seq_along(nm)) {
    rule(left[i],10,left[i]+sw[i],10,c(if(sim)truthCol else inputCol,colors)[i],
         c(2.35,lineW)[i],c("solid",patterns)[i])
    label(left[i]+sw[i]+gap,10,nm[i],sz,ink,1,h=0)
  }
}
stopifnot(nrow(curves)==1024,all(table(curves$family,curves$j)==256),
          all(is.finite(as.matrix(curves[c('x','truth',keys)]))),length(keys)==10)
colors[c(9,10)] <- c("#00734F","#CA6200")
patterns[c(9,10)] <- c("43","22")
lineW[c(9,10)] <- c(1.44,1.38)
mark <- function(x,y,i) {
 points(x,y,pch=if(i==9)21 else 23,col=colors[i],bg=if(i==9)"white" else colors[i],
        lwd=1.12,cex=if(i==9).53 else .60)
}
# No offsets, interpolation or changes to the original curves. The viewport clips
# the same piecewise linear traces. Symbols alternate between saved samples.
trace_sim <- function(a,d,detail=FALSE) {
 ux<-a$xx(d$x)
 lines(ux,a$yy(d$truth),col=truthCol,lwd=if(detail)1.78 else 2.35)
 for(k in c(8:3,1,2,10,9)){
  w<-if(detail)c(1.40,1.45,.93,.96,.96,1,.96,.98,1.22,1.22)[k] else lineW[k]*.86
  lines(ux,a$yy(d[[keys[k]]]),col=colors[k],lwd=w,lty=patterns[k])
 }
 if(detail)for(k in 9:10) {
  ix<-which(d$index%%2==(k%%2))
  mark(ux[ix],a$yy(d[[keys[k]]][ix]),k)
 }
}
# Match the symbols and the single key in both figures.
key <- function(sim) {
 draw_key(sim)
 nm<-c(if(sim)"Truth" else "Input",labs); ww<-strwidth(nm,cex=.84)
 sw<-c(10,11,12,10,12,12,12,10,12,13,12)
 step<-sw+2.3+ww
 left<-c(4,4+cumsum(step+(W-8-sum(step))/10)[-length(nm)])
 for(k in 10:11)mark(left[k]+sw[k]/2,10,k-1)
}
edge <- "#494949"
boxline <- function(r,b=.8) rect(r[1],r[3],r[2],r[4],border=edge,lwd=b,ljoin="mitre")
# Each zoom follows the exact piecewise-linear trace and clips at the same
# rectangle as the callout. Neighbouring samples preserve the crossing segments.
detail <- function(d,ax,lim,ry,xt,yt,x0,x1,y0,y1,side,upper,tag,H) {
  ix<-which(d$x>=lim[1]&d$x<=lim[2])
  stopifnot(length(ix)>=5,min(ix)>1,max(ix)<nrow(d),all(diff(ix)==1))
  roi<-c(ax$xx(lim),ax$yy(rev(ry)))
  under<-which(ax$xx(d$x)>=x0-22 & ax$xx(d$x)<=x1+4)
  col<-c(if("input"%in%names(d))"input" else "truth",keys)
  under<-seq(max(1,min(under)-1),min(nrow(d),max(under)+1))
  obs<-range(ax$yy(as.matrix(d[under,col])))
  room<-if(upper) obs[1]-y1-10 else y0-obs[2]
  cat(sprintf("%s  x=[%g,%g]  y=[%g,%g]  %d samples  clearance %.2f pt\n",tag,lim[1],lim[2],ry[1],ry[2],length(ix),room))
  stopifnot(room>1,if(side=="L")x1<roi[1] else x0-18>roi[2])
  boxline(roi,1.0)
  a<-if(side=="L")1 else 2
  b<-if(upper)3 else 4
  end.y<-if(upper)y0 else y1
  if(a==1){
    rule(roi[a],roi[b],x1,end.y,edge,.78,"42")
  } else {
    xx<-x0-if("input"%in%names(d))23 else 21
    lines(c(roi[a],xx,x0),c(roi[b],end.y,end.y),col=edge,lwd=.78,lty="42")
  }
  z<-axes(x0,y0,y1,x1-x0,lim,ry,yt,xt,small=TRUE,
          ytxt=if("input"%in%names(d)) as.character(yt) else sprintf("%.2f",yt),
          xtxt=if("input"%in%names(d)) as.character(xt) else sprintf("%.3f",xt))
  clip(x0,x1,y0,y1)
  trace_all(z,d[(min(ix)-1):(max(ix)+1),],TRUE)
  clip(0,W,0,H)
  boxline(c(x0,x1,y0,y1))
}
# Truth-determined intervals. The O rows show the deepest trough and the
# highest crest. The P rows show the signed apex and right support boundary.
left<-list(
 list(c(.511,.533),c(-.55,-.32),c(.515,.522,.529),c(-.50,-.43,-.36)),
 list(c(.420,.445),c(-.48,-.28),c(.424,.432,.440),c(-.45,-.38,-.31)),
 list(c(.471,.494),c(.65,1.055),c(.475,.483,.490),c(.70,.85,1)),
 list(c(.321,.346),c(-.895,-.65),c(.325,.333,.342),c(-.85,-.77,-.69)))
right<-list(
 list(c(.644,.666),c(.32,.58),c(.648,.655,.662),c(.35,.44,.53)),
 list(c(.600,.623),c(.25,.435),c(.604,.612,.619),c(.28,.34,.4)),
 list(c(.495,.527),c(-.10,.46),c(.500,.511,.522),c(0,.2,.4)),
 list(c(.360,.393),c(-.36,.08),c(.365,.377,.389),c(-.30,-.15,0)))
H1<-610
sim_figure<-function(){
 new_page("figure_1_simulation",H1); on.exit(dev.off())
 key(TRUE)
 for(i in 1:4) {
  law<-if(i<=2)"O" else "P"; j<-(i-1)%%2+1
  d<-curves[curves$family==law & curves$j==j,]
  stopifnot(identical(d$index,1:256),all(diff(d$x)>0))
  idx<-if(i<=2)c(which.min(d$truth),which.max(d$truth)) else c(which.max(abs(d$truth)),max(which(d$inside)))
  for(l in 1:2) {
    r<-if(l==1)left[[i]] else right[[i]]
    stopifnot(all(range(r[[1]],d$x[idx[l]])==r[[1]]),all(range(r[[2]],d$truth[idx[l]])==r[[2]]))
  }
  T<-43+141*(i-1); B<-T+116; L<-41
  name<-if(i<=2)"Oscillatory train" else "Isolated peak"
  label(L,T-10,sprintf("%s0%d.  %s",law,j,name),10.2,ink,3,h=0)
  if(i==1) label(432,T-10,expression(italic(n)==256*","~~sigma==0.15~~~~"10 replicates per function"),9,tick,h=1)
  yr<-if(i<=2)c(-.61,.61) else if(i==3)c(-.14,1.13) else c(-1.10,.14)
  yt<-if(i<=2)c(-.5,0,.5) else if(i==3)c(0,.5,1) else c(-1,-.5,0)
  stopifnot(all(range(yr,d$truth,as.matrix(d[keys]))==yr))
  a<-axes(L,T,B,390,c(-.004,1.004),yr,yt,seq(0,1,.25),showx=i==4,xtxt=c("0","0.25","0.5","0.75","1"))
  label(6,T+58,"Response",9.3,ink,rot=90)
  trace_all(a,d)
  for(l in 1:2){
   box<-if(l==1)left[[i]] else right[[i]]
   high<-if(i<=2) l==2 else i==3
   x0<-if(l==1)L+28 else L+314
   x1<-if(l==1)L+106 else L+386
   y0<-T+if(i<=2){if(high)2 else 68} else if(high)7 else 33
   y1<-y0+if(i<=2)35 else 63
   detail(d,a,box[[1]],box[[2]],box[[3]],box[[4]],x0,x1,y0,y1,if(l==1)"L" else "R",high,
          sprintf("%s0%d.%d",law,j,l),H1)
  }
 }
 label(236,601,"x",10,ink,3)
}
trace_raman<-function(a,d,detail=FALSE){
 x<-a$xx(d$x)
 for(k in c(8:3,1,2,10,9)){
  lines(x,a$yy(d[[keys[k]]]),col=colors[k],lwd=lineW[k]*.9,lty=patterns[k])
 }
 if(detail)for(k in 9:10){
  ix<-which(d$index%%4==if(k==9)1 else 3)
  mark(x[ix],a$yy(d[[keys[k]]][ix]),k)
 }
}
trace_all<-function(a,d,detail=FALSE) {
 if("input"%in%names(d))trace_raman(a,d,detail) else trace_sim(a,d,detail)
}

fits <- function(a,x,d,weight=1) {
    ix <- match(x,pulse$ps)
    stopifnot(!anyNA(ix), identical(names(d),keys))
    trace_raman(a,data.frame(x=x,index=ix,d),length(ix)<267)
}
app_panel <- function(T,heading,x,y,d,xr,yr,xt,yt,xlab,ylab,ram=FALSE){
  label(5,T-13,heading,11,ink,3,h=0)
  label(437,T-13,if(ram)"One 5 ms exposure, 800 channels" else "One scan, 267 delays, 10 methods",9,tick,h=1)
  L <- 44; B <- T + (if(ram) 186 else 201)
  a <- axes(L,T,B,389,xr,range(yr,y,as.matrix(d)),yt,xt)
  label(7,(T+B)/2,ylab,9.7,ink,rot=90)
  label(238,B+22,xlab,9.7,ink)
  a$trace(x,y,if(ram)inputCol else "#B8B8B8",if(ram)1.03 else 3.10)
  fits(a,x,d)
  inset <- function(title,x0,x1,zx,zy,zt,zv,left=FALSE) {
    ix <- which(x>=zx[1] & x<=zx[2])
    stopifnot(length(ix)>=(if(left)4L else 5L),all(diff(ix)==1))
    zx <- range(x[ix])
    zy <- range(zy,as.matrix(d[ix,]))
    roi <- c(a$xx(zx),a$yy(rev(zy)))
    y0 <- T+1; y1 <- T + (if(ram) 94 else 119)
    # Ensure the inset leaves every observation and fitted line visible.
    u <- a$xx(x)
    under <- which(u>=x0-1 & u<=x1+1)
    under <- seq(max(1,min(under)-1),min(length(x),max(under)+1))
    stopifnot(min(a$yy(y[under]),a$yy(as.matrix(d[under,])))>y1+1.5,
              if(left)x1<roi[1] else x0>roi[2],roi[3]>T,roi[4]<B)
    border <- "#606060"
    rect(roi[1],roi[3],roi[2],roi[4],border=border,lwd=1.02,ljoin="mitre")
    if(left) rule(roi[1],roi[3],x1,y0+11,border,.84,"42")
    else if(ram) rule(roi[2],roi[3],x0,y0+11,border,.84,"42")
    else rule(roi[2],roi[3],x0+3,y1,border,.84,"42")
    rect(x0,y0,x1,y1,col="white",border="#686868",lwd=.70,ljoin="mitre")
    label((x0+x1)/2,y0+8,title,9.2,ink,3)
    zoom <- axes(x0+25,y0+16,y1-15,x1-x0-34,zx,zy,zv,zt,small=TRUE)
    fits(zoom,x[ix],d[ix,],if(ram).93 else .76)
    if(left) {
      # Direct labels identify traces which nearly coincide at print size.
      peak <- ix[which.max(d$NOC[ix])]
      stopifnot(peak==ix[which.max(d$RAW[ix])])
      px <- zoom$xx(x[peak])
      label(zoom$xx(5.64),zoom$yy(34.34),"P-splines",8.1)
      rule(zoom$xx(5.665),zoom$yy(34.34),px,zoom$yy(d$PS[peak])-1.4,"#505050",.63)
      label(zoom$xx(5.671),zoom$yy(30.55),"RAW and NOC",8.1)
      rule(zoom$xx(5.687),zoom$yy(31.15),px,zoom$yy(d$NOC[peak])+1.6,"#505050",.63)
      label(zoom$xx(5.681),zoom$yy(26.23),"Kernel",8.1)
    }
  }
  inset("Main peak",48,196,c(5.60,5.76),c(24,35.1),c(5.61,5.65,5.70,5.75),seq(24,34,2),TRUE)
  inset("Post-peak oscillations",253,431,c(6.30,6.71),c(-4.65,-2.60),c(6.35,6.45,6.55,6.65),seq(-4.5,-3,.5))
}
apps_figure<-function(){
 H<-570
 new_page("figure_2_applications",H);on.exit(dev.off())
 key(FALSE)
 label(5,34,"(a)  Raman spectrum",11,ink,3,h=0)
 label(437,34,"One 5 ms exposure, 800 channels, 10 methods",9,tick,h=1)
 a<-axes(44,51,274,389,c(0,800),c(1018,1130),seq(1020,1120,20),seq(0,800,100))
 label(7,162,"Intensity",9.7,ink,rot=90)
 label(238,296,"Channel",9.7,ink)
 d<-transform(raman,x=channel,index=channel)
 a$trace(d$x,d$input,inputCol,.95)
 trace_all(a,d)
 detail(d,a,c(320,348),c(1056,1089),seq(320,348,7),seq(1060,1085,5),295,425,58,122,"R",TRUE,"Raman",H)
 app_panel(339,"(b)  Terahertz pulse",pulse$ps,pulse$input*1000,pulse[keys]*1000,
            c(-.19,13.5),c(-11.5,36),seq(0,12,2),c(-10,0,10,20,30),"Delay (ps)","Voltage (mV)")
}
sim_figure()
apps_figure()

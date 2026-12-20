# Combined figures from the validated study report and application predictions.
dst <- dest
read_saved <- function(f) read.delim(file.path(study,paste0(f,".tsv")),stringsAsFactors=FALSE)
curves <- read_saved("curves"); cells <- read_saved("cells"); support <- read_saved("support")
raman <- read.csv(raman_file); pulse <- read.csv(pulse_file)
keys <- c("RAW","NOC","EB0","SMASH4","PS","AP","SS","KERNEL")
labs <- c("RAW","NOC","EB0","SMASH4","P-spline","Adaptive P-spline","Smoothing spline","Kernel")
# Only the fitted traces and their legend keys carry color.
colors <- c("#204C88","#B02820","#547531","#754993","#157F80","#AB7517","#7C503C","#212121")
patterns <- c("solid","43","13","4212","63","6222","23","8222")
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
lineW <- c(1.64,1.74,1.13,1.07,1.12,1.08,1.10,1.18)
draw_key <- function(sim) {
  nm <- c(if(sim)"Truth" else "Input",labs); sz <- 8.4
  ww <- strwidth(nm,cex=sz/10)
  sw <- c(10,11,12,10,12,12,12,10,12); gap <- 2.3
  space <- (W-8-sum(ww+sw+gap))/(length(nm)-1)
  stopifnot(space>1.65)
  left <- c(4,4+cumsum(ww+sw+gap+space)[-length(nm)])
  for(i in seq_along(nm)) {
    rule(left[i],10,left[i]+sw[i],10,c(if(sim)truthCol else inputCol,colors)[i],
         c(2.35,lineW)[i],c("solid",patterns)[i])
    label(left[i]+sw[i]+gap,10,nm[i],sz,ink,1,h=0)
  }
}
fits <- function(a,x,d,weight=1) {
  stopifnot(nrow(d)==length(x),identical(names(d),keys))
  for(i in c(8:3,1,2))
    a$trace(x,d[[i]],colors[i],lineW[i]*weight,patterns[i])
}
fig_sim <- function(){
  new_page("figure_1_simulation",515); on.exit(dev.off())
  draw_key(TRUE)
  label(5,32,"(a)  Mean estimates",11,ink,3,h=0)
  label(437,32,expression(italic(n)==256*","~~sigma==0.15~~~~"10 replicates per function"),9,tick,h=1)
  for(i in 1:4){
    law <- if(i<=2)"O" else "P"; j <- (i-1)%%2+1
    data <- curves[curves$family==law & curves$j==j,]
    stopifnot(nrow(data)==256,all(diff(data$x)>0))
    L <- c(36,252)[j]; T <- if(i<=2)62 else 194
    name <- if(i<=2) "Oscillatory train" else "Isolated peak"
    label(L+90,T-11,sprintf("%s0%d.  %s",law,j,name),9.6,ink)
    yr <- if(i<=2)c(-.6,.6) else if(i==3)c(-.12,1.1) else c(-1.10,.12)
    yt <- if(i<=2)c(-.5,0,.5) else if(i==3)c(0,.5,1) else c(-1,-.5,0)
    xx <- seq(0,1,.25)
    a <- axes(L,T,T+96,180,c(-.01,1.01),range(yr,data$truth,as.matrix(data[keys])),yt,xx,TRUE,
              xtxt=c("0","0.25","0.5","0.75","1"))
    if(j==1)label(6,T+48,"Response",9.5,ink,rot=90)
    a$trace(data$x,data$truth,truthCol,2.35)
    fits(a,data$x,data[keys],.86)
    if(i>2)label(L+90,T+117,"x",10,ink,3)
  }
  label(5,335,"(b)  Paired MSE differences",11,ink,3,h=0)
  label(437,335,"40 functions per family",9,tick,h=1)
  regions(344)
}
regions <- function(top){
  dom <- c(-.055,.033); xt <- c(-.04,-.02,0,.02)
  headers <- c("Oscillatory trains","Isolated peaks")
  yy <- top+c(48,77,108)
  label(65,yy,c("Signal support","Background","Whole curve"),9.1,ink,h=1)
  for(i in 1:2) {
    f <- c("O","P")[i]
    primary <- function(d) d[d$family==f & d$condition=="G05" & d$term=="W",]
    loc <- primary(support); full <- primary(cells)
    stopifnot(setequal(loc$region,c("support","outside")),nrow(loc)==2L,nrow(full)==1L,all(loc$n==256),all(loc$sigma==.15),full$n==256,full$sigma==.15)
    k <- match(c("support","outside"),loc$region)
    x <- c(loc$estimate[k],full$estimate); se <- c(loc$MCSE[k],full$MCSE)
    lo <- x-2*se; hi <- x+2*se
    stopifnot(abs(x[1]+x[2]-x[3])<1e-10,all(lo>dom[1]),all(hi<dom[2]),all(se>0))
    left <- c(74,265)[i]; right <- left+168
    cx <- function(x) mapval(x,dom,left,right)
    label((left+right)/2,top+9,headers[i],9.8,ink)
    label((left+cx(0))/2,top+23,"NOC lower",8.6,ink,3)
    label((right+cx(0))/2,top+23,"RAW lower",8.6,ink,3)
    rule(cx(0),top+30,cx(0),top+119,"#666666",.88,"43")
    rule(left,top+119,right,top+119,axisCol,.85)
    rule(cx(xt),top+119,cx(xt),top+122,axisCol,.85)
    label(cx(xt),top+129,fmt(xt),8.7)
    for(h in 1:3) {
      y <- yy[h]; a <- cx(lo[h]); b <- cx(hi[h]); m <- cx(x[h])
      col <- ink
      rule(a,y,b,y,col,1.35); rule(c(a,b),y-3,c(a,b),y+3,col,1.12)
      points(m,y,pch=if(h==3)18 else 16,col=col,cex=if(h==3)1.26 else .89)
      at <- max(left+15,min(right-15,m))
      if(abs(at-cx(0))<19) at <- cx(0)-19
      label(at,y-9,sprintf("%+.4f",x[h]),8.9,ink,1)
    }
  }
  label(253,top+145,"MSE difference, NOC - RAW  (\u00d7 1,000)",9.6,ink,1)
  label(253,top+159,"Bars extend two paired Monte Carlo standard errors on each side.",8.6,tick)
}

# Enlarge existing fitted samples inside each window without interpolating.
# Only the main axes show the observed input. Insets share its physical units.
app_panel <- function(T,heading,x,y,d,xr,yr,xt,yt,xlab,ylab,ram=FALSE){
  label(5,T-13,heading,11,ink,3,h=0)
  label(437,T-13,if(ram)"One 5 ms exposure, 800 channels" else "One scan, 267 delays",9,tick,h=1)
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
  if(ram) {
    inset("First peak",291,431,c(150,271),c(989.5,993.5),c(160,190,220,250),990:993)
  } else {
    inset("Main peak",48,196,c(5.60,5.76),c(24,35.1),c(5.61,5.65,5.70,5.75),seq(24,34,2),TRUE)
    inset("Post-peak oscillations",253,431,c(6.30,6.71),c(-4.65,-2.60),c(6.35,6.45,6.55,6.65),seq(-4.5,-3,.5))
  }
}
fig_real <- function(){
  new_page("figure_2_applications",522); on.exit(dev.off())
  draw_key(FALSE)
  app_panel(47,"(a)  Raman spectrum",raman$raman_shift,raman$observed,raman[keys],
            c(34,1816),c(962.5,1006),seq(200,1700,300),seq(970,1000,10),
            "Raman coordinate","Intensity",TRUE)
  app_panel(291,"(b)  Terahertz pulse",pulse$ps,pulse$input*1000,pulse[keys]*1000,
            c(-.19,13.5),c(-11.5,36),seq(0,12,2),c(-10,0,10,20,30),
            "Delay (ps)","Voltage (mV)")
}
fig_sim()
fig_real()

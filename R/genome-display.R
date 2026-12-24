# cubit | standalone base R genome graphics
# Quick start: library(cubit); demoGenome("linear")
# See demoGenome below for five reproducible examples.
#
#' Draw circular, linear, comparative, ideogram or genome-wide maps
#'
#' @details Supply one-based inclusive coordinates. With an explicit step, only
#'   complete windows are used. Circular windows wrap across the origin. Skew is (G
#'   - C) / (G + C) and is missing for windows without G and C.
#' @param x Feature data frame. start and end are 1-based inclusive coordinates on
#'   the reference. Optional columns: label, strand (+, -, *), type, seqid, genome,
#'   numeric metrics. Circular start > end means an origin crossing. Use one row per
#'   segment. Overlapping features can overplot. Annotations must be supplied, and
#'   are never inferred from sequence alone.
#' @param genome_length Positive length, or named lengths keyed by seqid (ideogram,
#'   genomewide) or genome (comparative, one reference per genome). For one FASTA or
#'   DNA string the length may be omitted.
#' @param title Short title for the plot.
#' @param sequence One DNA string or single-record reference FASTA path for circular
#'   or linear plots. Bases other than ACGT are excluded from GC.
#' @param window Window width in bases. With no explicit step, the last bin can be
#'   shorter.
#' @param metric Numeric feature column. Fraction columns use a 0 to 1 scale. Other
#'   columns use a scale from zero to their observed maximum. Negative values are
#'   unsupported. NA indicates unmeasured features.
#' @param colors Named feature colors. Extra types receive automatic colors.
#' @param layout auto, circular, linear, comparative, ideogram or genomewide. Auto
#'   uses genome groups, then seqid, then declared topology, otherwise linear.
#' @param topology Explicit circular or linear topology for automatic selection.
#' @param tracks Single-reference track names: genes, GC, GCskew and optional
#'   numeric column names. Circular supports one feature metric. Linear supports
#'   several. Multi-reference views support one metric and no sequence tracks.
#' @param labels Show gene labels where space permits. Not used in chromosome views.
#' @param legend Show the color key.
#' @param features Alternative name for x, for earlier scripts.
#' @param file Optional PDF, SVG or PNG path. Defaults to the active device.
#' @param step Optional positive start increment up to window size for complete
#'   sliding windows.
#' @return An invisible list with layout, lengths, tracks and bins, including GC
#'   fractions and GC skew when requested.
#' @seealso \code{\link{demoGenome}}, \code{\link{exampleGenome}}
#' @family genome maps
#' @export
#' @examples
#' plotGenome(exampleGenome(), 16000, layout = "circular", metric = "GC3")
#' m <- plotGenome(sequence = "ACGTACGT", layout = "circular", window = 4, step = 1)
#' m$bins
plotGenome <- function(x=NULL, genome_length=NULL, title="Genome", sequence=NULL,
  window=200, metric=NULL, colors=c(CDS="#11698A",tRNA="#DE9327",rRNA="#209A85",
  control="#9861AB",gene="#11698A"),layout="auto",topology=NULL,tracks=NULL,
  labels=TRUE,legend=TRUE,features=NULL,file=NULL,step=NULL){
  if(!is.null(features)){
    if(!is.null(x)) stop("Choose x or features.")
    x <- features
  }
  whole <- function(z) is.numeric(z) && length(z)>0 && all(is.finite(z)&z>0&z==floor(z))
  if(!whole(window)||length(window)!=1) stop("Invalid window.")
  if(!is.null(sequence)){
    if(!is.character(sequence)||length(sequence)!=1||is.na(sequence)) stop("Supply one reference.")
    if(nchar(sequence)<1024 && file.exists(sequence)){
      z <- trimws(readLines(sequence,warn=FALSE))
      z <- z[nzchar(z)]
      if(sum(startsWith(z,">"))!=1 || !startsWith(z[1],">")) stop("Expected one FASTA record.")
      sequence <- paste0(z[-1],collapse="")
    }
    dna <- toupper(gsub("[[:space:]]","",sequence))
    if(!nzchar(dna)||grepl("[^ACGTRYSWKMBDHVN]",dna)) stop("Invalid DNA or FASTA path.")
    if(is.null(genome_length)) genome_length <- nchar(dna)
    if(length(genome_length)!=1 || genome_length!=nchar(dna)) stop("Reference length mismatch.")
  }
  if(!whole(genome_length)) stop("Supply full reference length(s) in bp.")
  storage.mode(genome_length) <- "double"
  if(is.null(x)) x <- data.frame(start=numeric(),end=numeric())
  if(!is.data.frame(x)||!all(c("start","end") %in% names(x))) stop("Expected start and end columns.")
  f <- as.data.frame(x)
  if(!nrow(f) && is.null(sequence)) stop("Supply feature rows or a reference sequence.")
  if(nrow(f)&&(!whole(f$start)||!whole(f$end))) stop("Coordinates must be positive integers.")
  for(k in c("label","type","strand","genome","seqid")){
    if(!k %in% names(f)) f[[k]] <- rep(switch(k,label="",type="gene",strand="*", "ref"),nrow(f))
    f[[k]] <- as.character(f[[k]])
    if(k!="label" && any(is.na(f[[k]])|!nzchar(f[[k]]))) stop("Missing ",k)
  }
  if(!all(f$strand %in% c("+","-","*"))) stop("Strand must be +, - or *.")
  if(!is.null(topology)) topology <- match.arg(topology,c("linear","circular"))
  layout <- match.arg(layout,c("auto","linear","circular","comparative","ideogram","genomewide"))
  many <- length(unique(f$genome))>1
  chrom <- length(unique(f$seqid))>1
  if(layout=="auto") layout <- if(many) "comparative" else if(chrom||length(genome_length)>1)
    "ideogram" else if(identical(topology,"circular")) "circular" else "linear"
  single <- layout %in% c("linear","circular")
  if(single && (many||chrom||length(genome_length)!=1)) stop("Choose one reference for this layout.")
  if(many && layout!="comparative") stop("Choose comparative for multiple genomes.")
  if(layout=="comparative" && any(vapply(split(f$seqid,f$genome),function(y)
      length(unique(y))>1,logical(1)))) stop("Select one reference per genome.")
  if(!single && !is.null(sequence)) stop("Sequence tracks require a single reference.")
  group <- if(layout=="comparative") f$genome else f$seqid
  if(single || (length(genome_length)==1 && is.null(names(genome_length))))
    names(genome_length) <- if(length(group)) group[1] else "ref"
  ids <- names(genome_length)
  if(is.null(ids)||anyNA(ids)||any(!nzchar(ids))||anyDuplicated(ids)||!all(group %in% ids))
    stop("Supply unique named lengths matching genome or seqid.")
  if(any(f$start>genome_length[group]|f$end>genome_length[group])) stop("Coordinate outside reference.")
  if(any(f$start>f$end)&&layout!="circular") stop("Origin crossing requires circular layout.")
  if(is.null(tracks)) tracks <- c(if(nrow(f)) "genes", if(!is.null(sequence)) c("GC","GCskew"))
  tracks <- unique(c(tracks,metric))
  if(!length(tracks)) stop("Provide annotations or a sequence.")
  metrics <- setdiff(tracks,c("genes","GC","GCskew"))
  if(layout!="linear" && length(metrics)>1) stop("Choose one feature metric for this layout.")
  if(layout=="genomewide") tracks <- metrics
  if(layout=="genomewide" && !length(metrics)) stop("Select a numeric feature metric.")
  if("genes" %in% tracks && !nrow(f)) stop("Gene tracks need annotations.")
  for(k in metrics){
    v <- f[[k]]
    if(!is.numeric(v)||!any(is.finite(v))||any(is.infinite(v)|v<0,na.rm=TRUE))
      stop("Expected a nonnegative numeric column with finite observations: ",k)
  }
  missingCols <- setdiff(unique(f$type),names(colors))
  if(length(missingCols)) colors[missingCols] <- grDevices::hcl.colors(length(missingCols),"Dark 3")
  key <- colors[names(colors) %in% f$type]
  metric <- if(length(metrics)) metrics[1] else NULL
  scaleMax <- function(v) max(1,v,na.rm=TRUE)
  val <- if(length(metrics)) f[[metric]]/scaleMax(f[[metric]])
  tag <- if(length(metrics)) paste0(metric," (0-",format(signif(scaleMax(f[[metric]]),4)),")")
  bins <- NULL
  gc <- "GC" %in% tracks
  skew <- "GCskew" %in% tracks
  genes <- "genes" %in% tracks
  if(gc||skew){
    if(is.null(sequence)) stop("GC and GCskew require sequence.")
    n <- unname(genome_length)
    if(is.null(step)) {
      lo <- seq(1,n,by=window)
      hi <- pmin(n,lo+window-1)
      width <- window
    } else {
      if(!whole(step)||length(step)!=1||step>window||window>n)
        stop("Require 1 <= step <= window <= sequence length.")
      circ <- layout=="circular"
      lo <- seq(1,if(circ) n else n-window+1,by=step)
      hi <- lo+window-1
      width <- step
      if(circ) dna <- paste0(dna,substr(dna,1,window-1))
    }
    nt <- strsplit(dna,"",fixed=TRUE)[[1]]
    count <- function(b) {
      cs <- c(0,cumsum(nt %in% b))
      cs[hi+1]-cs[lo]
    }
    G <- count("G")
    C <- count("C")
    den <- count(c("A","C","G","T"))
    hi <- (hi-1)%%n+1
    bins <- data.frame(start=lo,end=hi,GC=ifelse(den>0,(G+C)/den,NA_real_),
                       skew=ifelse(G+C>0,(G-C)/(G+C),NA_real_))
  }
  if(!is.null(bins) && !is.null(step)) attr(bins,"step") <- step
  if(!is.null(file)){
    w <- if(layout=="circular") 9 else 11
    h <- switch(layout,circular=9,linear=max(4,2+length(tracks)*1.13),
                genomewide=5.6,max(4.5,2+length(ids)*1.25))
    switch(tolower(tools::file_ext(file)),pdf=grDevices::pdf(file,w,h),
           png=grDevices::png(file,width=w,height=h,units="in",res=200),
           svg=grDevices::svg(file,w,h),stop("Use PDF, PNG or SVG."))
    on.exit(grDevices::dev.off())
  }
  op <- graphics::par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
  on.exit(graphics::par(op),add=TRUE,after=FALSE)
  ink <- "#19334B"
  if(layout=="circular"){
    n <- unname(genome_length)
    if(!labels||!genes) f$label <- rep("",nrow(f))
    if(sum(nzchar(f$label),na.rm=TRUE)>60){
      keep <- head(order((f$end-f$start)%%n,decreasing=TRUE),40)
      f$label[-keep] <- ""
      message("Showing labels for up to 40 longest features.")
    }
  graphics::plot.new()
  graphics::plot.window(c(-1.34,1.34),c(-1.40,1.28),asp=1)
  xy <- function(b,r) cbind(r*sin(2*pi*b/n),r*cos(2*pi*b/n))
  band <- function(a,b,r,h,col,d=0){
    tip <- min((b-a)*.35,n*.006)
    s <- seq(a+tip*(d<0),b-tip*(d>0),length.out=max(3,ceiling(900*(b-a)/n)))
    pts <- rbind(xy(s,r),if(d>0) xy(b,r+h/2),xy(rev(s),r+h),
                 if(d<0) xy(a,r+h/2))
    graphics::polygon(pts,col=col,border=NA)
  }
  ink <- "#19334B"
  for(r in c(.80,.91)) band(0,n,r,.085,"#EDF2F6")
  a <- f$start-1
  b <- f$end+n*(f$end<f$start)
  if(!is.null(val)) band(0,n,.645,.087,"#EFF3F5")
  for(i in seq_len(nrow(f))){
    plus <- f$strand[i]=="+"
    if(genes) band(a[i],b[i],if(plus || f$strand[i]=="*") .91 else .80,.085,
         colors[as.character(f$type[i])],if(f$strand[i]=="*") 0 else if(plus) 1 else -1)
    if(!is.null(val) && is.finite(val[i]))
      band(a[i],b[i],.645,.087*val[i],"#7551A0")
  }
  if(!is.null(bins)){
    if(gc) band(0,n,.48,.13,"#F0F4F6")
    if(skew) band(0,n,.412,.002,"#95A3B0")
    for(i in seq_len(nrow(bins))){
      l <- bins$start[i]-1
      u <- min(n,l+width)
      if(gc && is.finite(bins$GC[i])) band(l,u,.48,.13*bins$GC[i],"#435F76")
      v <- bins$skew[i]
      if(skew && is.finite(v)) band(l,u,.413,.06*v,if(v>=0)"#148978" else "#DC644A")
    }
  }
  ticks <- pretty(c(0,n),8)
  ticks <- ticks[ticks>=0 & ticks<.96*n]
  for(k in ticks){
    graphics::lines(xy(k,c(.781,.799)),col=ink)
    graphics::text(xy(k,.758),labels=k,cex=.61,col=ink)
  }
  mid <- ((a+b)/2)%%n
  for(side in c(-1,1)){
    if(!nrow(f)) next
    idx <- which(ifelse(mid<n/2,1,-1)==side & !is.na(f$label) & nzchar(as.character(f$label)))
    if(!length(idx)) next
    idx <- idx[order(cos(2*pi*mid[idx]/n))]
    yy <- xy(mid[idx],1.075)[,2]
    step <- min(.061,2.16/max(1,length(idx)-1))
    offsets <- (seq_along(idx)-1)*step
    yy <- pmin(1.08-max(offsets),cummax(pmax(-1.08,yy-offsets)))+offsets
    for(j in seq_along(idx)){
      i <- idx[j]
      x <- side*(sqrt(1.11^2-yy[j]^2)+.01)
      graphics::lines(rbind(xy(mid[i],1),xy(mid[i],1.025),c(x,yy[j])),col="#9AAEBA",lwd=.7)
      graphics::text(x+side*.012,yy[j],as.character(f$label[i]),adj=c((1-side)/2,.5),
                     cex=.78,font=2,col=ink)
    }
  }
  graphics::text(0,.065,title,font=2,cex=1.14,col=ink)
  graphics::text(0,-.04,paste(format(n,big.mark=",",scientific=FALSE),"bp"),col=ink)
  graphics::text(0,-.14,if(genes) "Outer + or *   /   Inner -" else "Circular",cex=.79,col="#50697B")
    if(!genes) key <- character()
    if(length(metrics)) key[tag] <- "#7551A0"
    drawKey <- function(y,key) if(legend && length(key))
      graphics::legend(0,y,legend=names(key),fill=key,horiz=TRUE,xjust=.5,
                       border=NA,bty="n",cex=min(.84,4.4/length(key)),text.col=ink)
    drawKey(-1.14,key)
    key <- character()
    if(gc) key["GC fraction"] <- "#435F76"
    if(skew) key[c("GC skew (+)","GC skew (-)")] <- c("#148978","#DC644A")
    drawKey(-1.25,key)
  } else {
    .cubPanels(f,genome_length,group,layout,title,genes,labels,legend,key,colors,
               metrics,scaleMax,bins,gc,skew)
  }
  invisible(list(layout=layout,lengths=genome_length,tracks=tracks,bins=bins))
}

#' Render multi-reference feature panels
#' @noRd
.cubPanels <- function(f,lens,group,layout,title,genes,labels,showKey,key,colors,
                       metrics,scaleMax,bins,gc,skew){
  ink <- "#19334B"
  muted <- "#496578"
  teal <- "#158878"
  purple <- "#734D9D"
  ids <- names(lens)
  track <- c(if(genes) "Genes",if(gc) "GC",if(skew) "GC skew",metrics)
  wide <- layout=="genomewide"
  lin <- layout=="linear"
  ideo <- layout=="ideogram"
  rows <- if(lin) length(track) else length(ids)
  upper <- if(wide) 3.3 else rows
  mx <- max(lens)
  x0 <- f$start-1
  x1 <- f$end
  mid <- (x0+x1)/2
  graphics::plot.new()
  graphics::plot.window(c(-.153,1.042),c(-.72,upper+.62))
  txt <- function(x,y,s,adj=.5,sz=.85,col=ink,font=1)
    graphics::text(x,y,s,adj=c(adj,.5),cex=sz,col=col,font=font)
  box <- function(x,y,u,v,col) graphics::rect(x,y,u,v,col=col,border=NA)
  txt(-.136,upper+.37,title,0,1.36,ink,2)
  txt(1,upper+.37,switch(layout,linear="LINEAR MAP",comparative="SHARED BP SCALE",
    ideogram="CHROMOSOME MAP",genomewide="FEATURE MIDPOINTS"),1,.77,muted,2)
  if(wide){
    m <- metrics[1]
    v <- f[[m]]
    lim <- scaleMax(v)
    gap <- sum(lens)*.009
    total <- sum(lens)+gap*(length(ids)-1)
    offset <- (cumsum(lens)-lens+(seq_along(ids)-1)*gap)/total
    ticks <- pretty(c(0,lim),5)
    for(t in ticks[ticks>=0 & ticks<=lim]){
      y <- t/lim*upper
      graphics::segments(0,y,1,y,col="#DEE7EA")
      txt(-.018,y,signif(t,4),1,.83,muted)
    }
    txt(-.11,upper/2,m,.5,.95,ink,2)
    for(i in seq_along(ids)){
      j <- which(group==ids[i] & is.finite(v))
      col <- c("#14638C","#138A79")[(i-1)%%2+1]
      graphics::points(offset[i]+mid[j]/total,upper*v[j]/lim,pch=16,
                       col=grDevices::adjustcolor(col,.78),cex=.86)
      box(offset[i],-.09,offset[i]+lens[i]/total,-.045,col)
      txt(offset[i]+lens[i]/total/2,-.24,ids[i],sz=.83,font=2)
    }
    med <- stats::median(v,na.rm=TRUE)
    graphics::segments(0,upper*med/lim,1,upper*med/lim,col="#BC5D33",lty=2,lwd=1.6)
    if(showKey) txt(0,-.54,paste("Dashed line: median",m,"=",signif(med,4)),0,.86,"#A54923")
    return(invisible(NULL))
  }
  div <- if(mx>=1e6) 1e6 else if(mx>=1000) 1000 else 1
  ticks <- pretty(c(0,mx/div),7)
  ticks <- ticks[ticks>=0 & ticks<=mx/div]
  xx <- ticks*div/mx
  graphics::segments(xx,-.055,xx,upper,col="#E6EEF1")
  txt(xx,-.18,ticks,sz=.82,col=muted)
  txt(-.02,-.18,if(div==1e6)"Mb" else if(div==1000)"kb" else "bp",1,.84,muted,2)
  metricCols <- c("#7551A0","#CF793A","#1B807B")
  for(i in seq_len(rows)){
    y <- rows-i+.5
    name <- if(lin) track[i] else ids[i]
    j <- which(group==ids[if(lin) 1 else i])
    end <- if(lin) 1 else lens[i]/mx
    txt(-.02,y,name,1,.94,ink,2)
    if(lin && name %in% c("GC","GC skew")){
      left <- (bins$start-1)/mx
      right <- if(is.null(attr(bins,"step"))) bins$end/mx else (bins$start-1+attr(bins,"step"))/mx
      if(name=="GC"){
        box(0,y-.33,1,y+.33,"#EFF4F7")
        box(left,y-.33,right,y-.33+.66*bins$GC,"#435F76")
        txt(-.02,y-.23,"0 to 1",1,.71,muted)
      } else {
        box(0,y-.33,1,y+.33,"#F5F8F9")
        graphics::segments(0,y,1,y,col="#9DAEB8")
        box(left,y,right,y+.33*bins$skew,ifelse(bins$skew>=0,teal,"#D66143"))
        txt(-.02,y-.23,"-1 to 1",1,.71,muted)
      }
      next
    }
    if(lin && name %in% metrics){
      v <- f[[name]]
      lim <- scaleMax(v)
      box(0,y-.33,1,y+.33,"#EFF4F7")
      box(x0/mx,y-.33,x1/mx,y-.33+.66*v/lim,metricCols[(match(name,metrics)-1)%%3+1])
      txt(-.02,y-.23,paste("0 to",signif(lim,4)),1,.71,muted)
      next
    }
    if(ideo){
      box(0,y-.18,end,y+.18,"#DCE6EC")
      if(genes) box(x0[j]/mx,y-.16,x1[j]/mx,y+.16,colors[f$type[j]])
      txt(end,y+.32,paste(format(lens[i],big.mark=",",scientific=FALSE),"bp"),1,.74,muted)
    } else if(genes){
      graphics::segments(0,y,end,y,col="#A6BBC7",lwd=1.3)
      last <- rep(-1,2)
      for(h in j[order(x0[j])]){
        l <- x0[h]/mx
        r <- x1[h]/mx
        side <- if(f$strand[h]=="-") -1 else 1
        z <- y+side*.113
        d <- min(.008,(r-l)*.36)
        a <- c(l,l,r-d,r,r-d)
        if(side<0) a <- l+r-a
        if(f$strand[h]=="*") a <- c(l,l,r,r,r)
        graphics::polygon(a,z+c(-.094,.094,.094,0,-.094),col=colors[f$type[h]],border=NA)
        lab <- f$label[h]
        if(labels && !is.na(lab)&&nzchar(lab)){
          idx <- if(side>0) 1 else 2
          w <- graphics::strwidth(lab,cex=.72,font=2)
          if(mid[h]/mx-w/2>last[idx]+.007){
            txt(mid[h]/mx,y+.32*side,lab,sz=.72,font=2)
            last[idx] <- mid[h]/mx+w/2
          }
        }
      }
    }
    if(!lin && length(metrics)){
      v <- f[[metrics[1]]]
      base <- y-if(ideo) .4 else .49
      graphics::segments(0,base,end,base,col="#DFD6EB")
      box(x0[j]/mx,base,x1[j]/mx,base+.18*v[j]/scaleMax(v),purple)
    }
  }
  if(!genes) key <- character()
  if(!lin && length(metrics)) key[paste0(metrics[1]," (0-",signif(scaleMax(f[[metrics[1]]]),4),")")] <- purple
  if(skew) key[c("Positive skew","Negative skew")] <- c(teal,"#D66143")
  if(showKey && length(key)) graphics::legend(.48,-.36,xjust=.5,horiz=TRUE,legend=names(key),
    fill=key,bty="n",border=NA,text.col=ink,cex=min(.86,5.4/length(key)))
}
#' Return annotations for the simulated 16,000 bp circle
#'
#' @return A data frame of synthetic features and illustrative scores.
#' @seealso \code{\link{plotGenome}}, \code{\link{demoGenome}}
#' @family genome maps
#' @export
#' @examples
#' head(exampleGenome())
exampleGenome <- function(){
  labs <- c("F","12S","V","16S","L1","ND1","I","Q","M","ND2","W","A","N",
            "C","Y","COX1","S1","D","COX2","K","ATP8","ATP6","COX3","G",
            "ND3","R","ND4L","ND4","H","S2","L2","ND5","ND6","E","CYTB","T","P","D-loop")
  w <- c(75,935,72,1510,72,960,68,72,70,1030,72,70,72,70,72,1540,72,70,
         690,70,201,675,780,72,350,72,300,1375,72,72,72,1800,528,70,1140,72,72,990)
  ends <- round(16000*cumsum(w)/sum(w))
  type <- ifelse(w<100,"tRNA",ifelse(labs %in% c("12S","16S"),"rRNA",
                 ifelse(labs=="D-loop","control","CDS")))
  data.frame(start=c(1,ends[-length(ends)]+1),end=ends,
             strand=ifelse(labs %in% c("Q","A","N","C","Y","S1","ND6","E","P"),"-","+"),
             type=type,label=labs,GC3=ifelse(type=="CDS",.48+.31*sin(seq_along(w)),NA))
}

#' Draw a simulated example of a genome layout
#'
#' @param layout One of "circular", "linear", "comparative", "ideogram" or
#'   "genomewide".
#' @param file Optional PDF, PNG or SVG output path.
#' @return The plotGenome result invisibly.
#' @seealso \code{\link{plotGenome}}, \code{\link{exampleGenome}}
#' @family genome maps
#' @export
#' @examples
#' demoGenome("linear")
demoGenome <- function(layout="circular",file=NULL){
  layout <- match.arg(layout,c("circular","linear","comparative","ideogram","genomewide"))
  f <- exampleGenome()
  # Deterministic simulated DNA. This demonstration does not change the RNG state.
  i <- seq_len(16000)
  u <- (sin(i*742.4)*8523)%%1
  dna <- paste0(ifelse(u<.21+.12*sin(i/440),"G",ifelse(u<.42+.11*cos(i/715),"C",
                 ifelse(u<.71,"A","T"))),collapse="")
  if(layout=="circular") return(invisible(plotGenome(f,16000,"Simulated mtDNA",dna,
                            80,"GC3",topology="circular",file=file)))
  g <- data.frame(start=seq(200,14200,1000),end=seq(940,14940,1000),
                  label=sprintf("g%02d",1:15),strand=rep(c("+","-","+"),5),
                  type=rep(c("CDS","CDS","CDS","tRNA","CDS"),3))
  g$GC3 <- ifelse(g$type=="CDS",.52+.26*sin(1:15),NA)
  g$ENC <- ifelse(g$type=="CDS",42+12*cos(1:15),NA)
  if(layout=="linear") return(invisible(plotGenome(g,16000,"Simulated linear reference",
         dna,100,tracks=c("genes","GC","GCskew","GC3","ENC"),file=file)))
  if(layout=="comparative"){
    d <- do.call(rbind,lapply(1:3,function(i){
      z <- g[seq_len(16-i),]
      z$genome <- paste("Genome",LETTERS[i])
      if(i==2) z$label[4:7] <- rev(z$label[4:7])
      z$strand[i*3] <- "-"
      z
    }))
    return(invisible(plotGenome(d,c("Genome A"=16000,"Genome B"=14800,"Genome C"=13500),
      "Simulated genome organization",file=file)))
  }
  lens <- c(Chr1=80,Chr2=69,Chr3=62,Chr4=48,Chr5=37)*1e6
  d <- do.call(rbind,lapply(seq_along(lens),function(i){
    k <- seq_len(90-i*7)
    p <- k/(max(k)+1)
    at <- round(lens[i]*p)
    data.frame(seqid=names(lens)[i],start=at,end=at+round(lens[i]*(.003+.006*(sin(k)+1)/2)),
        type="CDS",GC3=.51+.18*sin(12*p+i)+.12*cos(k*13.7))
  }))
  plotGenome(d,lens,if(layout=="ideogram") "Simulated chromosomes" else "Simulated GC3 across chromosomes",
             layout=layout,metric="GC3",file=file)
}

plotRSCU <- function(x) {
    if(is.list(x) && is.matrix(x$rscu)) x <- x$rscu
    m <- .num(x)
    graphics::barplot(colMeans(m,na.rm=TRUE),las=2,cex.names=.6,col="#166E87",ylab="Mean RSCU")
    graphics::abline(h=1,lty=2)
}
.plot_data <- function(x) if(is.list(x) && !is.null(x$summary)) x$summary else x
.plot_group <- function(group,n) {
    if(is.null(group)) return(factor(rep("All",n)))
    if(length(group)!=n || anyNA(group)) stop("Supply one group per observation.")
    droplevels(as.factor(group))
}
.scatter_cub <- function(x,y,group,xlab,ylab,xlim=NULL,ylim=NULL,fit=FALSE,centroid=FALSE,curve=FALSE,parity=FALSE) {
    if(!is.numeric(x) || !is.numeric(y) || length(x)!=length(y)) stop("Missing numeric plot columns.")
    g <- .plot_group(group,length(x))
    keep <- is.finite(x) & is.finite(y)
    if(!any(keep) && !parity) stop("No finite pairs.")
    x <- x[keep]
    y <- y[keep]
    g <- droplevels(g[keep])
    pal <- grDevices::hcl.colors(max(1,nlevels(g)),"Dark 3")
    sym <- rep(c(16,17,15,18,3,8),length.out=nlevels(g))
    graphics::plot(x,y,xlab=xlab,ylab=ylab,xlim=xlim,ylim=ylim,type="n")
    if(curve) {
        t <- seq(0,1,length.out=201)
        graphics::lines(t,2+t+29/(t^2+(1-t)^2),lty=2)
    }
    if(parity) graphics::abline(h=.5,v=.5,lty=2,col="grey50")
    models <- list()
    centers <- matrix(NA_real_,nlevels(g),2,dimnames=list(levels(g),c("x","y")))
    for(i in seq_len(nlevels(g))) {
        k <- as.integer(g)==i
        graphics::points(x[k],y[k],col=pal[i],pch=sym[i])
        centers[i,] <- c(mean(x[k]),mean(y[k]))
        if(centroid) graphics::points(centers[i,1],centers[i,2],pch=21,bg=pal[i],cex=1.8)
        if(fit && length(unique(x[k]))>=2) {
            model <- stats::lm(GC12~GC3,data=data.frame(GC12=y[k],GC3=x[k]))
            models[[levels(g)[i]]] <- model
            xx <- range(x[k])
            graphics::lines(xx,stats::predict(model,data.frame(GC3=xx)),col=pal[i],lwd=2)
        }
    }
    if(nlevels(g)>1) graphics::legend("top",inset=c(0,-.13),xpd=NA,levels(g),col=pal,pch=sym,
        ncol=min(nlevels(g),5),bty="n",cex=.8)
    if(fit && !length(models)) stop("Need variable GC3 within a group.")
    invisible(if(fit) {if(is.null(group)) models[[1]] else models} else centers)
}
plotENC <- function(x,group=NULL,code=NULL) {
    if(is.null(code)) code <- if(is.null(x$code)) 1L else x$code
    geneticCode(code)
    d <- .plot_data(x)
    .scatter_cub(d$GC3s,d$ENC,group,"GC3s","ENC",c(0,1),
                 range(c(20,61,d$ENC),finite=TRUE),curve=code!=2)
}
plotNeutrality <- function(x,group=NULL) {
    d <- .plot_data(x)
    .scatter_cub(d$GC3,d$GC12,group,"GC3","GC12",fit=TRUE)
}
plotPR2 <- function(x,group=NULL,centroid=!is.null(group)) {
    d <- .plot_data(x)
    .scatter_cub(d$G3_GC3,d$A3_AT3,group,"G3 / (G3 + C3)","A3 / (A3 + T3)",
                 c(0,1),c(0,1),centroid=centroid,parity=TRUE)
}
plotHeatmap <- function(x) {
    stats::heatmap(.num(x),scale="none",Rowv=NA,Colv=NA,
                   col=grDevices::hcl.colors(60,"BluYl"))
}
plotConcordance <- function(x) plotHeatmap(concordance(x))
plotPCA <- function(x) graphics::plot(codonPCA(x)$x[,1:2,drop=FALSE],pch=19,col="#156487")
plotCOA <- function(x) {
    a <- codonCOA(x)$rows
    if(ncol(a)<2) stop("Need two correspondence axes.")
    graphics::plot(a[,1],a[,2],pch=19,xlab="CA1",ylab="CA2",col="#16796E")
}
plotComposition <- function(x) {
    a <- t(as.matrix(x[,c("A","C","G","T")]))
    graphics::barplot(a,names.arg=x$id,col=c("#166E87","#E3A038","#15766F","#8B618B"),
                      legend.text=rownames(a),ylab="Base fraction",las=2)
}
plotStability <- function(x) {
    i <- seq_len(nrow(x))
    graphics::plot(x$rho,i,xlim=c(-1,1),xlab="Spearman rho",ylab="",yaxt="n",pch=19)
    graphics::segments(x$lower,i,x$upper,i)
    graphics::axis(2,at=i,labels=paste(x$first,x$second,sep="/"),las=1,cex.axis=.65)
}
plotNetwork <- function(x,threshold=0.7) {
    a <- .num(x)
    e <- codonNetwork(a,threshold)
    t <- 2*pi*seq_len(ncol(a))/ncol(a)
    u <- cos(t)
    v <- sin(t)
    graphics::plot(u,v,asp=1,xlim=c(-1.4,1.4),ylim=c(-1.4,1.4),axes=FALSE,xlab="",ylab="",type="n")
    i <- match(e$from,colnames(a))
    j <- match(e$to,colnames(a))
    if(nrow(e)) graphics::segments(u[i],v[i],u[j],v[j],col=ifelse(e$rho>0,"#16796E","#B5442C"),lwd=2*abs(e$rho))
    graphics::points(u,v,pch=19)
    graphics::text(u*1.16,v*1.16,colnames(a),cex=.75)
    invisible(e)
}
rscu_plot <- function(x=NULL,average=NULL,code=NULL,rscu_pdata=NULL) {
    if(!is.null(rscu_pdata)) {
        if(!is.null(x)) stop("Supply x or rscu_pdata, not both.")
        x <- rscu_pdata
    }
    if(is.null(average) && (is.matrix(x) || (is.data.frame(x) && is.null(x$rscu))))
        return(plotRSCU(x))
    rscu_plot3(x,if(is.null(average)) FALSE else average,code)
}
plot_heatmap <- function(x,group=NULL,cluster=FALSE) {
    m <- .num(x)
    if(is.null(group) && !cluster && min(dim(m))>1 && all(is.finite(m)) &&
       diff(range(m))>0) return(plotHeatmap(m))
    .annotated_map(x,group,cluster)
}

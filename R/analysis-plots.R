plotRSCU <- function(x) {
    m <- .num(x)
    graphics::barplot(colMeans(m,na.rm=TRUE),las=2,cex.names=.6,col="#166E87",ylab="Mean RSCU")
    graphics::abline(h=1,lty=2)
}
plotENC <- function(x) {
    graphics::plot(x$GC3s,x$ENC,xlim=c(0,1),xlab="GC3s",ylab="ENC",col="#156487",pch=19)
    t <- seq(0,1,length.out=201)
    graphics::lines(t,2+t+29/(t^2+(1-t)^2),lty=2)
}
plotNeutrality <- function(x) {
    model <- stats::lm(GC12~GC3,data=x)
    graphics::plot(x$GC3,x$GC12,xlab="GC3",ylab="GC12",pch=19,col="#197B78")
    graphics::abline(model,col="#B5442C")
    invisible(model)
}
plotPR2 <- function(x) {
    graphics::plot(x$G3_GC3,x$A3_AT3,xlim=0:1,ylim=0:1,xlab="G3 / (G3 + C3)",
                   ylab="A3 / (A3 + T3)",col="#156487",pch=19)
    graphics::abline(h=.5,v=.5,lty=2)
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
rscu_plot <- function(x) {
    if(is.data.frame(x) && "rscu" %in% names(x)) return(rscu_plot3(x))
    plotRSCU(x)
}
plot_heatmap <- function(x) plotHeatmap(x)

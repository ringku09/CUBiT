#' Display mean RSCU by codon
#'
#' @param x A cubit result or sample-by-codon RSCU matrix.
#' @return Draws on the current graphics device for visual inspection.
#' @seealso \code{\link{rscu_plot}}, \code{\link{rscu_plot2}},
#'   \code{\link{rscu_plot3}}, \code{\link{plotRSCUHeatmap}}
#' @family analysis plots
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' plotRSCU(cubit(dna))
plotRSCU <- function(x) {
    if(is.list(x) && is.matrix(x$rscu)) x <- x$rscu
    m <- .num(x)
    graphics::barplot(colMeans(m,na.rm=TRUE),las=2,cex.names=.6,col="#166E87",ylab="Mean RSCU")
    graphics::abline(h=1,lty=2)
}
#' Extract a summary table from a result or pass through its input
#' @noRd
.plot_data <- function(x) if(is.list(x) && !is.null(x$summary)) x$summary else x
#' Validate group labels and drop empty levels
#' @noRd
.plot_group <- function(group,n) {
    if(is.null(group)) return(factor(rep("All",n)))
    if(length(group)!=n || anyNA(group)) stop("Supply one group per observation.")
    droplevels(as.factor(group))
}
#' Draw grouped scatter plots with optional regressions and reference lines
#' @noRd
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
#' Compare finite ENC and GC3s values with a reference curve for tables 1 and 11
#'
#' @details The standard curve is suppressed for table 2. For a mitochondrial
#'   summary table supply code = 2 explicitly.
#' @param x A cubit result or table with GC3s and ENC.
#' @param group Optional group labels in sample order.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid). NULL uses the analysis code when
#'   available, otherwise 1.
#' @return Group centers invisibly after drawing.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{expectedENC}}, \code{\link{enc_ratio}}
#' @family analysis plots
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' plotENC(cubit(dna))
plotENC <- function(x,group=NULL,code=NULL) {
    if(is.null(code)) code <- if(is.null(x$code)) 1L else x$code
    geneticCode(code)
    d <- .plot_data(x)
    .scatter_cub(d$GC3s,d$ENC,group,"GC3s","ENC",c(0,1),
                 range(c(20,61,d$ENC),finite=TRUE),curve=code!=2)
}
#' Plot GC12 against GC3 with a fitted regression line
#'
#' @details Regression describes association and cannot establish selection.
#' @param x A cubit result or table with GC3 and GC12.
#' @param group Optional group labels in sample order.
#' @return An lm fit or a list of fits by group, invisibly.
#' @seealso \code{\link{get_neutral}}, \code{\link{neutralityTest}}
#' @family analysis plots
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' plotNeutrality(cubit(dna))
plotNeutrality <- function(x,group=NULL) {
    d <- .plot_data(x)
    .scatter_cub(d$GC3,d$GC12,group,"GC3","GC12",fit=TRUE)
}
#' Plot third-position ratios against parity lines
#'
#' @param x A cubit result or table with A3_AT3 and G3_GC3.
#' @param group Optional group labels in sample order.
#' @param centroid Mark the mean of complete PR2 coordinates per group.
#' @return Group centers invisibly after drawing.
#' @seealso \code{\link{get_pr2}}, \code{\link{pr2_seqs}}, \code{\link{pr2Test}}
#' @family analysis plots
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' plotPR2(cubit(dna))
plotPR2 <- function(x,group=NULL,centroid=!is.null(group)) {
    d <- .plot_data(x)
    .scatter_cub(d$G3_GC3,d$A3_AT3,group,"G3 / (G3 + C3)","A3 / (A3 + T3)",
                 c(0,1),c(0,1),centroid=centroid,parity=TRUE)
}
#' Plot an unscaled numeric matrix
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @return The invisible heatmap result from stats::heatmap.
#' @seealso \code{\link{plot_heatmap}}, \code{\link{plotConcordance}}
#' @family analysis plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' plotHeatmap(m)
plotHeatmap <- function(x) {
    stats::heatmap(.num(x),scale="none",Rowv=NA,Colv=NA,
                   col=grDevices::hcl.colors(60,"BluYl"))
}
#' Display a heatmap of index correlations
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @return The invisible heatmap result from stats::heatmap.
#' @seealso \code{\link{plot_heatmap}}, \code{\link{plotHeatmap}}
#' @family analysis plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' plotConcordance(m)
plotConcordance <- function(x) plotHeatmap(concordance(x))
#' Display the first two principal component scores
#'
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @return Draws on the current graphics device for visual inspection.
#' @seealso \code{\link{codonPCA}}, \code{\link{clrTransform}},
#'   \code{\link{ilrTransform}}, \code{\link{aitchison}}
#' @family analysis plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' plotPCA(m)
plotPCA <- function(x) graphics::plot(codonPCA(x)$x[,1:2,drop=FALSE],pch=19,col="#156487")
#' Plot sample coordinates on the first two correspondence axes
#'
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @return Draws on the current graphics device for visual inspection.
#' @seealso \code{\link{codonCOA}}
#' @family analysis plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' plotCOA(m)
plotCOA <- function(x) {
    a <- codonCOA(x)$rows
    if(ncol(a)<2) stop("Need two correspondence axes.")
    graphics::plot(a[,1],a[,2],pch=19,xlab="CA1",ylab="CA2",col="#16796E")
}
#' Display stacked base fractions by sequence
#'
#' @param x A composition table with id, A, C, G and T.
#' @return Bar midpoint positions invisibly.
#' @seealso \code{\link{strandAnalysis}}, \code{\link{composition}},
#'   \code{\link{get_component}}, \code{\link{nucl_freq}}
#' @family analysis plots
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' plotComposition(composition(dna))
plotComposition <- function(x) {
    a <- t(as.matrix(x[,c("A","C","G","T")]))
    graphics::barplot(a,names.arg=x$id,col=c("#166E87","#E3A038","#15766F","#8B618B"),
                      legend.text=rownames(a),ylab="Base fraction",las=2)
}
#' Plot bootstrap intervals for pairwise rank correlations
#'
#' @param x A table from indexStability().
#' @return Draws on the current graphics device for visual inspection.
#' @seealso \code{\link{plotRSCU}}, \code{\link{plotENC}},
#'   \code{\link{plotNeutrality}}, \code{\link{plotPR2}}
#' @family analysis plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' set.seed(1)
#' plotStability(indexStability(m, B = 99))
plotStability <- function(x) {
    i <- seq_len(nrow(x))
    graphics::plot(x$rho,i,xlim=c(-1,1),xlab="Spearman rho",ylab="",yaxt="n",pch=19)
    graphics::segments(x$lower,i,x$upper,i)
    graphics::axis(2,at=i,labels=paste(x$first,x$second,sep="/"),las=1,cex.axis=.65)
}
#' Display thresholded correlations in a circular network
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param threshold Minimum absolute Spearman correlation for an edge.
#' @return The edge table from codonNetwork(), invisibly.
#' @seealso \code{\link{plotRSCU}}, \code{\link{plotENC}},
#'   \code{\link{plotNeutrality}}, \code{\link{plotPR2}}
#' @family analysis plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' plotNetwork(m)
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
#' Draw a bar plot of mean synonymous usage
#'
#' @param x A cubit result, a sample-by-codon RSCU matrix or a long table with
#'   codon, rscu and AA or amino_acid.
#' @param average Average finite RSCU values per codon, weighting each sample
#'   equally. NULL preserves legacy matrix bar plots.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid). NULL uses the analysis code when
#'   available, otherwise 1.
#' @param rscu_pdata A cubit result, a sample-by-codon RSCU matrix or a long table
#'   with codon, rscu and AA or amino_acid.
#' @return A ggplot or a patchwork composition when a key is included.
#' @seealso \code{\link{plotRSCU}}, \code{\link{rscu_plot2}},
#'   \code{\link{rscu_plot3}}, \code{\link{plotRSCUHeatmap}}
#' @family analysis plots
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   d <- rusc_seq("GCTGCCGCAGCG")
#'   print(rscu_plot(d))
#' }
rscu_plot <- function(x=NULL,average=NULL,code=NULL,rscu_pdata=NULL) {
    if(!is.null(rscu_pdata)) {
        if(!is.null(x)) stop("Supply x or rscu_pdata, not both.")
        x <- rscu_pdata
    }
    if(is.null(average) && (is.matrix(x) || (is.data.frame(x) && is.null(x$rscu))))
        return(plotRSCU(x))
    rscu_plot3(x,if(is.null(average)) FALSE else average,code)
}
#' Display a numeric matrix with optional row groups and clustering
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param group Optional group labels in sample order.
#' @param cluster Cluster both dimensions of a complete matrix.
#' @return An invisible heatmap result or pheatmap object, depending on annotations and clustering.
#' @seealso \code{\link{plotHeatmap}}, \code{\link{plotConcordance}}
#' @family analysis plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' plot_heatmap(m)
plot_heatmap <- function(x,group=NULL,cluster=FALSE) {
    m <- .num(x)
    if(is.null(group) && !cluster && min(dim(m))>1 && all(is.finite(m)) &&
       diff(range(m))>0) return(plotHeatmap(m))
    .annotated_map(x,group,cluster)
}

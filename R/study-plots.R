#' Compare ENC and codon adaptation across groups
#'
#' @param x A table containing ENC and CAI.
#' @param group Optional group labels in sample order.
#' @return Group centers invisibly after drawing.
#' @seealso \code{\link{calculateCAI}}, \code{\link{get_cai.enc}},
#'   \code{\link{cai_seqs}}
#' @family study plots
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' plotCAI(get_cai.enc(dna, 1:3))
plotCAI <- function(x,group=NULL) {
    .scatter_cub(x$ENC,x$CAI,group,"ENC","CAI",ylim=c(0,1))
}

#' Compare P2 distributions by gene or group
#'
#' @details P2 = (WWC + SST) / (WWY + SSY), where W means A or T, S means G or C and
#'   Y means C or T. A zero denominator gives NA.
#' @param x A vector of P2 fractions, a cubit result or a table with P2 or p2.
#' @param group Optional group labels in sample order.
#' @return Draws on the current graphics device for visual inspection.
#' @seealso \code{\link{p2Components}}, \code{\link{get_p2}}, \code{\link{rscu2p2}}
#' @family study plots
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' plotP2(cubit(dna))
plotP2 <- function(x,group=NULL) {
    d <- .plot_data(x)
    if(is.data.frame(d)) {
        if(is.null(group)) group <- d$gene
        d <- if(is.null(d$P2)) d$p2 else d$P2
    }
    if(!is.numeric(d) || !any(is.finite(d)) || any(d<0 | d>1,na.rm=TRUE))
        stop("Provide finite P2 fractions in [0,1].")
    g <- .plot_group(group,length(d))
    graphics::boxplot(d~g,ylab="P2",xlab="",las=2,ylim=c(0,1),
                      col=grDevices::hcl.colors(nlevels(g),"Pastel 1"))
    graphics::abline(h=.5,lty=2,col="grey40")
}

#' Extract and group finite ENC ratios
#' @noRd
.ratios <- function(x,group) {
    if(is.data.frame(x)) {
        if(all(c("ENC","expected") %in% names(x))) x <- .ratio(x$expected-x$ENC,x$expected)
        else x <- if(is.null(x$ratio)) x$ENCratio else x$ratio
    }
    if(!is.numeric(x) || !any(is.finite(x))) stop("Supply finite ENC ratios.")
    g <- .plot_group(group,length(x))
    split(x[is.finite(x)],g[is.finite(x)],drop=TRUE)
}
#' Show ENC ratio densities with shaded interquartile ranges
#'
#' @param x A numeric vector of ENC ratios, a ratio table or encTest output.
#' @param group Optional group labels in sample order.
#' @return A list of density estimates, invisibly.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{expectedENC}}, \code{\link{enc_ratio}}
#' @family study plots
#' @export
#' @examples
#' plotENCDensity(c(-0.8, -0.1, 0.1, 0.3, 0.4, -0.1, 0.01, 0.6))
plotENCDensity <- function(x,group=NULL) {
    v <- .ratios(x,group)
    if(any(vapply(v,function(z) length(unique(z))<2,TRUE))) stop("Need variation in each group.")
    ds <- lapply(v,stats::density)
    pal <- grDevices::hcl.colors(length(ds),"Dark 3")
    graphics::plot(range(unlist(lapply(ds,"[[","x"))),c(0,max(unlist(lapply(ds,"[[","y")))),
                   type="n",xlab="ENC ratio",ylab="Density")
    for(i in seq_along(ds)) {
        d <- ds[[i]]
        q <- stats::quantile(v[[i]],c(.25,.75))
        xx <- c(q[1],d$x[d$x>q[1] & d$x<q[2]],q[2])
        graphics::polygon(c(q[1],xx,q[2]),c(0,stats::approx(d$x,d$y,xx)$y,0),
                          col=grDevices::adjustcolor(pal[i],.2),border=NA)
        graphics::lines(d,col=pal[i],lwd=2)
    }
    if(length(v)>1) graphics::legend("topright",names(ds),col=pal,lty=1,bty="n")
    invisible(ds)
}
#' Show percentages of sequences per ENC ratio bin
#'
#' @param x A numeric vector of ENC ratios, a ratio table or encTest output.
#' @param group Optional group labels in sample order.
#' @param breaks Increasing ratio bin boundaries covering every finite value.
#' @return A matrix of percentages by bin and group, invisibly.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{expectedENC}}, \code{\link{enc_ratio}}
#' @family study plots
#' @export
#' @examples
#' plotENCRatio(c(-0.8, -0.1, 0.1, 0.3, 0.4, -0.1, 0.01, 0.6))
plotENCRatio <- function(x,group=NULL,breaks=c(-Inf,-.1,.1,.3,Inf)) {
    v <- .ratios(x,group)
    if(!is.numeric(breaks) || length(breaks)<2 || anyNA(breaks) ||
       is.unsorted(breaks,strictly=TRUE)) stop("Use increasing bin boundaries.")
    pct <- sapply(v,function(z) {
        bins <- cut(z,breaks,right=FALSE,include.lowest=TRUE)
        if(anyNA(bins)) stop("Breaks must cover all observations.")
        100*table(bins)/length(z)
    },simplify=FALSE)
    m <- do.call(cbind,pct)
    graphics::barplot(m,col=grDevices::hcl.colors(nrow(m),"TealGrn"),ylab="Sequences (%)",
        ylim=c(0,125),legend.text=rownames(m),args.legend=list(horiz=TRUE,bty="n",cex=.7))
    invisible(m)
}

#' Draw a matrix with optional group annotations
#' @noRd
.annotated_map <- function(x,group,cluster,columns=NULL,...) {
    if(!requireNamespace("pheatmap",quietly=TRUE)) stop("Install pheatmap to draw annotated maps.")
    m <- .num(x)
    if(is.null(rownames(m))) rownames(m) <- paste0("sample",seq_len(nrow(m)))
    if(anyDuplicated(rownames(m)) || anyDuplicated(colnames(m)) ||
       !any(is.finite(m)) || any(is.infinite(m))) stop("Need unique labels and finite values.")
    if(cluster && anyNA(m)) stop("Clustering requires complete data.")
    opts <- list(...)
    if(!is.null(group)) opts$annotation_row <- data.frame(Group=.plot_group(group,nrow(m)),
                                                         row.names=rownames(m))
    if(!is.null(columns)) opts$annotation_col <- columns
    if(is.null(opts$breaks) && diff(range(m,na.rm=TRUE))==0) {
        mid <- mean(m,na.rm=TRUE)
        opts$breaks <- seq(mid-.5,mid+.5,length.out=if(is.null(opts$color)) 101 else length(opts$color)+1)
    }
    opts$mat <- m
    opts$cluster_rows <- cluster && nrow(m)>1
    opts$cluster_cols <- cluster && ncol(m)>1
    invisible(do.call(pheatmap::pheatmap,opts))
}
#' Annotate an RSCU matrix by amino acid and sample group
#'
#' @param x A cubit result or sample-by-codon RSCU matrix.
#' @param group Optional group labels in sample order.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid). NULL uses the analysis code when
#'   available, otherwise 1.
#' @param cluster Cluster both dimensions of a complete matrix.
#' @param ... Additional arguments forwarded to the underlying plotting function.
#' @return An invisible pheatmap object.
#' @seealso \code{\link{plotRSCU}}, \code{\link{rscu_plot}},
#'   \code{\link{rscu_plot2}}, \code{\link{rscu_plot3}}
#' @family study plots
#' @export
#' @examples
#' if (requireNamespace("pheatmap", quietly = TRUE)) {
#'   set.seed(12)
#'   aa <- geneticCode()
#'   sense <- names(aa)[aa != "*"]
#'   dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                   letters[1:8])
#'   plotRSCUHeatmap(cubit(dna))
#' }
plotRSCUHeatmap <- function(x,group=NULL,code=NULL,cluster=FALSE,...) {
    if(is.list(x) && is.matrix(x$rscu)) {
        if(is.null(code)) code <- x$code
        if(!is.null(x$code) && x$code!=code) stop("Conflicting genetic codes.")
        x <- x$rscu
    }
    m <- .num(x)
    aa <- geneticCode(if(is.null(code)) 1L else code)[colnames(m)]
    if(anyNA(aa) || any(aa=="*") || any(m<0,na.rm=TRUE)) stop("Supply RSCU for sense codons.")
    ann <- data.frame(AA=unname(aa),row.names=colnames(m))
    .annotated_map(m,group,cluster,ann,...)
}
#' Display a numeric matrix of RDA scores or loadings
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param group Optional group labels in sample order.
#' @param cluster Cluster both dimensions of a complete matrix.
#' @param ... Additional arguments forwarded to the underlying plotting function.
#' @return An invisible pheatmap object.
#' @seealso \code{\link{plotRDA}}, \code{\link{get_rda}}, \code{\link{cubRdaTest}}
#' @family study plots
#' @export
#' @examples
#' if (requireNamespace("pheatmap", quietly = TRUE)) {
#'   m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#'   rownames(m) <- letters[1:8]
#'   plotRDAHeatmap(m)
#' }
plotRDAHeatmap <- function(x,group=NULL,cluster=FALSE,...) {
    .annotated_map(x,group,cluster,...)
}
#' Plot constrained ordination scores and predictor correlations
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param predictors Numeric predictor matrix in matching row order.
#' @param group Optional group labels in sample order.
#' @return A list containing scores, correlations and R2, invisibly.
#' @seealso \code{\link{plotRDAHeatmap}}, \code{\link{get_rda}},
#'   \code{\link{cubRdaTest}}
#' @family study plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' env <- cbind(temp = 1:8, site = c(1:4, 4:1))
#' plotRDA(m, env)
plotRDA <- function(x,predictors,group=NULL) {
    a <- .num(x)
    b <- .num(predictors)
    if(!is.null(rownames(a)) && !is.null(rownames(b)) && !identical(rownames(a),rownames(b)))
        stop("Match predictor rows to response rows.")
    fit <- get_rda(a,b)
    s <- fit$ordination$sdev
    if(fit$rank!=ncol(b) || length(s)<2 || s[2]<=s[1]*1e-8 || s[1]<1e-12)
        stop("Need full rank predictors and two constrained axes.")
    z <- fit$ordination$x[,1:2,drop=FALSE]
    arrows <- stats::cor(b,z)
    pct <- round(100*s^2/sum(s^2),1)
    lim <- max(abs(z))*1.35
    .scatter_cub(z[,1],z[,2],group,paste0("RDA1 (",pct[1],"%)"),paste0("RDA2 (",pct[2],"%)"),
                 c(-lim,lim),c(-lim,lim))
    graphics::abline(h=0,v=0,lty=3,col="grey70")
    k <- sqrt(rowSums(arrows^2))>1e-6
    end <- arrows[k,,drop=FALSE]*lim*.72
    if(nrow(end)) {
        graphics::arrows(0,0,end[,1],end[,2],length=.08,col="#B5442C")
        graphics::text(end*1.14,labels=rownames(end),cex=.85,col="#903323")
    }
    invisible(list(scores=z,correlations=arrows,R2=fit$R2))
}
#' Show the percentage of variance explained by each principal component
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @return Percentage of variance by component, invisibly.
#' @seealso \code{\link{codonPCA}}, \code{\link{clrTransform}},
#'   \code{\link{ilrTransform}}, \code{\link{aitchison}}
#' @family study plots
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' plotScree(m)
plotScree <- function(x) {
    if(!inherits(x,"prcomp")) x <- codonPCA(x)
    v <- x$sdev^2
    if(!is.finite(sum(v)) || sum(v)<=0) stop("No variation.")
    pct <- 100*v/sum(v)
    graphics::barplot(pct,names.arg=seq_along(v),xlab="Principal component",
                      ylab="Variance explained (%)",col="#166E87")
    invisible(pct)
}
#' Draw a labelled tree with optional tip groups in five layouts
#'
#' @param tree An ape phylo object with unique tip labels.
#' @param group Labels in tip order or named by tip.
#' @param layout Choose fan, phylogram, cladogram, unrooted or radial.
#' @param ... Additional arguments to ape::plot.phylo.
#' @return The input tree invisibly after drawing.
#' @seealso \code{\link{get_tree}}, \code{\link{plotTreeAlignment}}
#' @family study plots
#' @export
#' @examples
#' if (requireNamespace("ape", quietly = TRUE)) {
#'   tree <- ape::read.tree(text = "((a:1,b:2):2,(c:2,d:1):2);")
#'   plotPhylogeny(tree)
#' }
plotPhylogeny <- function(tree,group=NULL,layout="fan",...) {
    if(!requireNamespace("ape",quietly=TRUE)) stop("Install ape for phylogenetic plots.")
    layout <- match.arg(layout,c("fan","phylogram","cladogram","unrooted","radial"))
    if(!inherits(tree,"phylo") || anyDuplicated(tree$tip.label)) stop("Expected a labelled phylo tree.")
    if(!is.null(names(group))) {
        if(anyDuplicated(names(group)) || !setequal(names(group),tree$tip.label)) stop("Group names must match tips.")
        group <- group[tree$tip.label]
    }
    g <- .plot_group(group,length(tree$tip.label))
    pal <- if(is.null(group)) "black" else grDevices::hcl.colors(nlevels(g),"Dark 3")
    graphics::plot(tree,type=layout,tip.color=pal[as.integer(g)],...)
    if(!is.null(group)) graphics::legend("topleft",levels(g),col=pal,pch=16,bty="n",cex=.75)
    invisible(tree)
}
#' Align nucleotide tiles with the corresponding phylogeny tips
#'
#' @param tree An ape phylo object with unique tip labels.
#' @param alignment Named aligned DNA strings, one per tip.
#' @param sites Optional one-based alignment column indices.
#' @return The site matrix in display order, invisibly.
#' @seealso \code{\link{get_tree}}, \code{\link{plotPhylogeny}}
#' @family study plots
#' @export
#' @examples
#' if (requireNamespace("ape", quietly = TRUE)) {
#'   tree <- ape::read.tree(text = "((a:1,b:2):2,(c:2,d:1):2);")
#'   aln <- c(d = "TC-T", b = "AGGT", c = "TTTT", a = "TGCA")
#'   plotTreeAlignment(tree, aln, 2:4)
#' }
plotTreeAlignment <- function(tree,alignment,sites=NULL) {
    if(!requireNamespace("ape",quietly=TRUE)) stop("Install ape for phylogenetic plots.")
    if(!inherits(tree,"phylo") || anyDuplicated(tree$tip.label) || !is.character(alignment) ||
       anyNA(alignment) || anyDuplicated(names(alignment)) || !setequal(names(alignment),tree$tip.label) ||
       length(unique(nchar(alignment)))!=1 || any(!nzchar(alignment)))
        stop("Supply one aligned DNA string per unique tree tip, named by tip.")
    a <- do.call(rbind,strsplit(toupper(alignment[tree$tip.label]),"",fixed=TRUE))
    if(any(!a %in% strsplit("ACGTNRYKMSWBDHV-?","")[[1]])) stop("Invalid aligned DNA.")
    if(!is.null(sites)) {
        if(!is.numeric(sites) || !length(sites) || anyNA(sites) ||
           any(!sites %in% seq_len(ncol(a)))) stop("Invalid alignment positions.")
        a <- a[,sites,drop=FALSE]
    }
    # Use ape's actual y coordinates so ladderized and rotated trees align.
    old <- graphics::par(mar=c(2,1,2,1))
    on.exit(graphics::par(old))
    n <- nrow(a)
    graphics::plot(tree,type="phylogram",use.edge.length=FALSE,show.tip.label=FALSE,
                   x.lim=c(0,3*n),y.lim=c(.4,n+.6),no.margin=FALSE)
    env <- ape::.PlotPhyloEnv
    pos <- get("last_plot.phylo",envir=env)
    y <- pos$yy[seq_len(n)]
    size <- min(.85,.85*n/max(graphics::strwidth(tree$tip.label)))
    graphics::text(n,y,tree$tip.label,adj=0,cex=size)
    pal <- c(A="#13876B",C="#3677AE",G="#DA971A",T="#CA5147","-"="#EEEEEE")
    dx <- n/ncol(a)
    for(i in seq_len(n)) {
        left <- 2*n+dx*(seq_len(ncol(a))-1)
        col <- unname(pal[a[i,]])
        col[is.na(col)] <- "grey65"
        graphics::rect(left,y[i]-.42,left+dx,y[i]+.42,col=col,border=NA)
        if(dx>graphics::strwidth("A",cex=.65))
            graphics::text(left+dx/2,y[i],a[i,],col="white",cex=.65)
    }
    graphics::title(main="Aligned sites",cex.main=.9)
    invisible(a[order(y),,drop=FALSE])
}

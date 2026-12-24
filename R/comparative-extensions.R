#' Summarize overlapping, in-frame windows of coding DNA
#'
#' @param x Named coding DNA sequences.
#' @param width,step Positive integers in codons, not nucleotides.
#' @param code Translation table ID or named map from geneticCode().
#' @param FUN Optional function taking a coding string and returning one number.
#' @return One row per complete window with inclusive one-based base positions,
#'   GC3, GC3s, GC4d, ENC, P2 and optional score. Short sequences are skipped
#'   with a warning. An error is raised if no window fits.
#' @details Terminal stops are removed. Overlapping windows are dependent and
#'   short windows can lack the classes needed to estimate ENC.
#' @family comparative extensions
#' @export
#' @examples
#' codonWindows("ATGGCTGCCTTTTAA", 2, FUN = function(s) get_p2(s))
codonWindows <- function(x,width,step=1L,code=1L,FUN=NULL) {
    width <- .test_B(width)
    step <- .test_B(step)
    x <- .dna(x)
    if(any(validateCDS(x,code)$status!="ok")) stop("Supply valid coding DNA.")
    aa <- geneticCode(code)
    rows <- lapply(names(x),function(id) {
        s <- x[[id]]
        n <- nchar(s)/3-as.integer(aa[substring(s,nchar(s)-2)]=="*")
        if(n<width) {
            warning("Skipping short sequence ",id,call.=FALSE)
            return(NULL)
        }
        i <- seq(1,n-width+1,by=step)
        start <- 3*i-2
        end <- start+3*width-1
        z <- stats::setNames(substring(s,start,end),paste0("window",i))
        m <- codonCounts(z,code)
        out <- data.frame(id=id,start=start,end=end,
            GC3=rowSums(m[,grepl("[GC]$",colnames(m)),drop=FALSE])/width,
            GC3s=get_GC3s(z,code),GC4d=get_GC4d(m,code),ENC=.enc_matrix(m,code),
            P2=get_p2(z),row.names=NULL)
        if(!is.null(FUN)) out$score <- vapply(z,FUN,numeric(1))
        out
    })
    ans <- do.call(rbind,rows)
    if(is.null(ans)) stop("No complete windows.")
    ans
}

#' Plot a codon-window metric by midpoint
#'
#' @param x Output of codonWindows().
#' @param metric Numeric column name in the window table.
#' @return The input table invisibly. Positions are relative to each CDS.
#' @family comparative extensions
#' @export
#' @examples
#' plotCodonWindows(codonWindows("ATGGCTGCCTTT", 2))
plotCodonWindows <- function(x,metric="GC3") {
    y <- x[[metric]]
    if(!is.numeric(y)||!any(is.finite(y))) stop("Choose an observed metric.")
    mid <- (x$start+x$end)/2
    ids <- unique(x$id)
    pal <- grDevices::hcl.colors(length(ids),"Dark 3")
    graphics::plot(mid,y,type="n",xlab="CDS midpoint (bp)",ylab=metric)
    for(i in seq_along(ids)) {
        j <- x$id==ids[i]
        graphics::lines(mid[j],y[j],type="b",col=pal[i],pch=16)
    }
    if(length(ids)>1) graphics::legend("topright",ids,col=pal,lty=1,bty="n")
    invisible(x)
}

#' Compare relative synonymous codon usage across replicated groups
#'
#' @inheritParams get_GC4d
#' @inheritParams cubGroupTest
#' @return A list with per-sample RSCU, group means, finite sample counts,
#'   omnibus tests and pairwise contrasts for auto mode.
#' @details Only multi-codon families enter the tests. Absent families have
#'   missing RSCU. Auto uses ranks and adjusts contrasts jointly. For other
#'   methods use cubPostHoc on the RSCU matrix with a compatible pairwise test.
#' @family comparative extensions
#' @export
#' @examples
#' s <- c("GCTGCT","GCTGCC","GCCGCC","GCCGCT")
#' compareRSCU(s,rep(c("A","B"),each=2))$means[,c("GCT","GCC")]
compareRSCU <- function(x,group,code=NULL,method="auto",block=NULL,B=1999L,adjust="BH") {
    a <- .test_counts(x,code)
    g <- .design(group,nrow(a$m),block)
    m <- a$m
    for(j in a$fam) {
        v <- m[,j,drop=FALSE]
        m[,j] <- length(j)*.ratio(v,rowSums(v))
    }
    m <- m[,as.integer(unlist(a$fam)),drop=FALSE]
    m <- m[,colSums(is.finite(m))>0,drop=FALSE]
    if(!ncol(m)) stop("No represented synonymous families.")
    n <- rowsum(is.finite(m)*1,g,reorder=TRUE)
    means <- .ratio(rowsum(m,g,na.rm=TRUE,reorder=TRUE),n)
    list(rscu=m,means=means,n=n,group=g,
         tests=cubGroupTest(m,g,method,block,B,adjust),
         pairwise=if(method=="auto" && nlevels(g)>2) cubPostHoc(m,g,method,block,B,adjust))
}

#' Plot RSCU distributions for one codon across groups
#'
#' @param x Result from compareRSCU().
#' @param codon One represented DNA triplet.
#' @param style One of box, histogram or scatter. Scatter uses sample order.
#' @return The plotted RSCU values invisibly.
#' @family comparative extensions
#' @export
#' @examples
#' d <- compareRSCU(c("GCTGCT","GCTGCC","GCCGCC","GCCGCT"),c(1,1,2,2))
#' plotRSCUDistribution(d,"GCT")
plotRSCUDistribution <- function(x,codon,style="box") {
    style <- match.arg(style,c("box","histogram","scatter"))
    y <- x$rscu[,codon]
    g <- x$group
    pal <- grDevices::hcl.colors(nlevels(g),"Dark 3")
    if(style=="box") graphics::boxplot(y~g,col=pal,ylab="RSCU",main=codon)
    if(style=="scatter") {
        graphics::plot(seq_along(y),y,col=pal[g],pch=16,xlab="Sample",ylab="RSCU",main=codon)
        graphics::legend("topright",levels(g),pch=16,col=pal,bty="n")
    }
    if(style=="histogram") {
        br <- pretty(range(y,finite=TRUE),n=10)
        h <- vapply(split(y,g),function(z) {
            z <- z[is.finite(z)]
            if(length(z)) graphics::hist(z,breaks=br,plot=FALSE)$counts else integer(length(br)-1)
        },numeric(length(br)-1))
        graphics::barplot(t(h),beside=TRUE,col=pal,names.arg=br[-1],legend.text=levels(g),
                          xlab="RSCU bin upper bound",ylab="Samples",main=codon)
    }
    invisible(y)
}

#' Test functional categories for overrepresentation among selected genes
#'
#' @param selected Unique gene IDs in the subset of interest.
#' @param sets Named list of gene ID vectors, for example KEGG or COG categories.
#' @param universe All eligible gene IDs, including unannotated genes.
#' @param adjust Multiple testing method passed to p.adjust.
#' @return Table of overlaps, expected counts, fold enrichment and upper-tail
#'   hypergeometric p-values adjusted across categories with eligible members.
#' @details Categories are intersected with the specified universe. Use a
#'   prespecified selection rule and an appropriate sampling background.
#' @family comparative extensions
#' @export
#' @examples
#' geneSetEnrichment(c("a","b"),list(one=c("b","c"),two="d"),letters[1:8])
geneSetEnrichment <- function(selected,sets,universe,adjust="BH") {
    ids <- function(v) is.character(v)&&length(v)>0&&!anyNA(v)&&all(nzchar(v))&&!anyDuplicated(v)
    if(!ids(universe)||!ids(selected)||!all(selected %in% universe)||
       !is.list(sets)||!ids(names(sets))||!all(vapply(sets,is.character,TRUE)))
        stop("Supply unique gene IDs, matching universe and named gene sets.")
    sets <- lapply(sets,intersect,y=universe)
    sets <- sets[lengths(sets)>0]
    if(!length(sets)) stop("No eligible gene sets.")
    n <- lengths(sets)
    k <- vapply(sets,function(s) sum(s %in% selected),0)
    N <- length(universe)
    expected <- n*length(selected)/N
    p <- stats::phyper(k-1,n,N-n,length(selected),lower.tail=FALSE)
    data.frame(term=names(sets),size=n,hits=k,expected=expected,fold=k/expected,
               p=p,adjusted=stats::p.adjust(p,method=adjust),row.names=NULL)
}

#' Display functional categories ranked by adjusted enrichment p-value
#'
#' @param x Table from geneSetEnrichment().
#' @param top Maximum number of categories to draw.
#' @return The displayed rows invisibly.
#' @family comparative extensions
#' @export
#' @examples
#' plotEnrichment(geneSetEnrichment("a",list(one="a",two="b"),letters))
plotEnrichment <- function(x,top=15L) {
    d <- head(x[order(x$adjusted,-x$fold),],.test_B(top))
    graphics::barplot(rev(d$fold),names.arg=rev(d$term),horiz=TRUE,las=1,
                      xlab="Fold enrichment",col="#107873")
    graphics::abline(v=1,lty=2)
    invisible(d)
}

#' Compare two pooled codon sets by exact contingency tests
#'
#' @inheritParams get_GC4d
#' @param group Two labels in row order. The first factor level is the numerator.
#' @param level Comparison denominator, one of family, block or global.
#' @param adjust Adjustment method for the tested sense codons.
#' @return Codon, both pooled counts, odds ratio, p-value and adjusted p-value.
#' @details Fisher tests condition on pooled counts. They do not account for
#'   biological replication. Use compareRSCU for independent sample inference.
#'   Empty margins and singleton families are untestable.
#' @family comparative extensions
#' @export
#' @examples
#' d <- codonSetTest(c("GCTGCTGCC","GCCGCCGCT"),c("A","B"))
#' d[d$codon=="GCT", ]
codonSetTest <- function(x,group,code=NULL,level="family",adjust="BH") {
    a <- .test_counts(x,code)
    g <- droplevels(as.factor(group))
    if(length(g)!=nrow(a$m)||anyNA(g)||nlevels(g)!=2L) stop("Supply two groups in row order.")
    m <- rowsum(a$m,g,reorder=TRUE)
    k <- colnames(m)
    aa <- geneticCode(a$code)[k]
    key <- switch(match.arg(level,c("family","block","global")),
        family=aa,block=paste(aa,substr(k,1,2)),global=rep("all",length(k)))
    fit <- vapply(seq_along(k),function(i) {
        tab <- cbind(m[,i],rowSums(m[,key==key[i],drop=FALSE])-m[,i])
        if(any(rowSums(tab)==0)||any(colSums(tab)==0)) return(c(NA_real_,NA_real_))
        z <- stats::fisher.test(tab)
        c(unname(z$estimate),z$p.value)
    },numeric(2))
    data.frame(codon=k,first=levels(g)[1],second=levels(g)[2],n1=m[1,],n2=m[2,],
               odds_ratio=fit[1,],p=fit[2,],adjusted=stats::p.adjust(fit[2,],method=adjust),
               row.names=NULL)
}

#' Ordinate samples directly on complete variable RSCU columns
#'
#' @inheritParams get_GC4d
#' @param scale Standardize each retained column before PCA.
#' @param pseudocount Nonnegative amount added to each codon count.
#' @return A prcomp result with an extra dropped field listing excluded codons.
#' @details This uses RSCU directly. codonPCA uses centered log ratios of counts.
#'   Without smoothing, a family missing from any sample is excluded.
#' @family comparative extensions
#' @export
#' @examples
#' rscuPCA(c("GCTGCT","GCCGCC","GCCGCT"))$x
rscuPCA <- function(x,code=NULL,scale=FALSE,pseudocount=0) {
    a <- .test_counts(x,code)
    if(!is.numeric(pseudocount)||length(pseudocount)!=1||!is.finite(pseudocount)||pseudocount<0)
        stop("Use a nonnegative pseudocount.")
    m <- a$m+pseudocount
    for(j in .families(m,a$code)) {
        v <- m[,j,drop=FALSE]
        m[,j] <- .ratio(v,rowMeans(v))
    }
    keep <- apply(m,2,function(z) all(is.finite(z)) && length(unique(z))>1)
    if(!any(keep)) stop("No complete variable codons.")
    fit <- stats::prcomp(m[,keep,drop=FALSE],scale.=scale)
    fit$dropped <- colnames(m)[!keep]
    fit
}

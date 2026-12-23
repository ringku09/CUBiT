# Rows are independent samples. For linked genes first aggregate by replicate.
.num <- function(x) {
    x <- as.matrix(x)
    if(!is.numeric(x)||!nrow(x)||!ncol(x)) stop("Supply a nonempty numeric matrix.")
    if(is.null(colnames(x))) colnames(x) <- paste0("v",seq_len(ncol(x)))
    x
}
clrTransform <- function(x,pseudocount=0.5) {
    x <- .num(x)
    if(any(!is.finite(x))||any(x<0)||any(rowSums(x)==0)||length(pseudocount)!=1||
       !is.finite(pseudocount)||pseudocount<0||any(x+pseudocount<=0)) stop("Invalid counts or pseudocount.")
    a <- log(x+pseudocount)
    a-rowMeans(a)
}
ilrTransform <- function(x,pseudocount=0.5) {
    a <- clrTransform(x,pseudocount)
    if(ncol(a)<2) stop("Need at least two columns.")
    a %*% qr.Q(qr(stats::contr.helmert(ncol(a))))
}
aitchison <- function(x,pseudocount=0.5) stats::dist(clrTransform(x,pseudocount))
codonPCA <- function(x,pseudocount=0.5) stats::prcomp(clrTransform(x,pseudocount),scale.=FALSE)
codonCOA <- function(x) {
    a <- .num(x)
    if(any(!is.finite(a))||any(a<0)||any(rowSums(a)==0)) stop("Use nonnegative counts with positive row totals.")
    a <- a[,colSums(a)>0,drop=FALSE]
    if(min(dim(a))<2) stop("Need two nonempty rows and columns.")
    p <- a/sum(a)
    r <- rowSums(p)
    c <- colSums(p)
    e <- outer(r,c)
    z <- svd((p-e)/sqrt(e))
    k <- seq_len(min(dim(a))-1)
    scores <- function(mat,mass) {
        m <- sweep(mat[,k,drop=FALSE],2,z$d[k],"*")/sqrt(mass)
        rownames(m) <- names(mass)
        m
    }
    list(rows=scores(z$u,r),columns=scores(z$v,c),inertia=z$d[k]^2)
}
compareGroups <- function(x,group) {
    x <- .num(x)
    g <- droplevels(factor(group))
    if(anyNA(g)||length(g)!=nrow(x)||nlevels(g)!=2) stop("Two independent groups required.")
    m <- t(apply(x,2,function(z) {
        a <- z[g==levels(g)[1]&is.finite(z)]
        b <- z[g==levels(g)[2]&is.finite(z)]
        p <- if(min(length(a),length(b))<2||length(unique(c(a,b)))<2)
            NA_real_ else stats::wilcox.test(a,b,exact=FALSE)$p.value
        c(n1=length(a),n2=length(b),medianDifference=stats::median(b)-stats::median(a),p=p)
    }))
    data.frame(feature=colnames(x),first=levels(g)[1],second=levels(g)[2],m,
               adjusted=stats::p.adjust(m[,"p"],"BH"),row.names=NULL)
}
concordance <- function(x,method=c("spearman","kendall","pearson")) {
    stats::cor(.num(x),method=match.arg(method),use="pairwise.complete.obs")
}
indexStability <- function(x,B=500L) {
    a <- .num(x)
    if(nrow(a)<3||ncol(a)<2||B<2||B!=floor(B)) stop("Need three samples, two indices and two resamples.")
    pairs <- utils::combn(ncol(a),2)
    do.call(rbind,lapply(seq_len(ncol(pairs)),function(i){
        v <- a[,pairs[,i],drop=FALSE]
        v <- v[stats::complete.cases(v),,drop=FALSE]
        rho <- function(m) if(nrow(m)<3 || any(apply(m,2,stats::sd)==0)) NA_real_ else
            stats::cor(m[,1],m[,2],method="spearman")
        b <- replicate(B,rho(v[sample.int(nrow(v),replace=TRUE),,drop=FALSE]))
        q <- stats::quantile(b,c(.025,.975),na.rm=TRUE,names=FALSE)
        data.frame(first=colnames(v)[1],second=colnames(v)[2],n=nrow(v),rho=rho(v),
                   lower=q[1],upper=q[2],valid=sum(is.finite(b)))
    }))
}
codonNetwork <- function(x,threshold=0.7) {
    r <- concordance(x)
    i <- which(upper.tri(r)&abs(r)>=threshold,arr.ind=TRUE)
    data.frame(from=rownames(r)[i[,1]],to=colnames(r)[i[,2]],rho=r[i])
}
compute_MAF <- function(genodata) {
    m <- if(is.null(dim(genodata))) matrix(genodata,ncol=1) else .num(genodata)
    if(!all(m[!is.na(m)] %in% 0:2)) stop("Expected diploid dosages 0, 1 or 2.")
    p <- colMeans(m,na.rm=TRUE)/2
    p[is.nan(p)] <- NA_real_
    pmin(p,1-p)
}
hamming_distance <- function(x,y) {
    if(!length(x)||length(x)!=length(y)) stop("Expected equal length vectors.")
    mean(x!=y)
}
get_rda <- function(x,predictors) {
    a <- .num(x)
    b <- .num(predictors)
    if(nrow(a)!=nrow(b)||nrow(a)<3||any(!is.finite(c(a,b)))) stop("Use complete matched observations.")
    z <- scale(a,scale=FALSE)
    fit <- stats::lm.fit(cbind(1,b),z)
    if(fit$df.residual<1 || sum(z^2)==0) stop("No residual degrees of freedom or no variation.")
    list(ordination=stats::prcomp(fit$fitted.values),R2=sum(fit$fitted.values^2)/sum(z^2),rank=fit$rank-1)
}
df2matrix <- function(x) {
    a <- as.matrix(x[,-1,drop=FALSE])
    rownames(a) <- as.character(x[[1]])
    a
}
arr_count <- function(val,arr) sum(arr==val)
arr_counts <- function(val,arr) which(trimws(arr)==trimws(val))

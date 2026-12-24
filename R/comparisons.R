# Sun-style frequency-weighted homozygosity by first-two-base subfamily.
.sun_enc <- function(m,code) {
    aa <- geneticCode(code)[colnames(m)]
    families <- split(seq_len(ncol(m)),paste(aa,substr(colnames(m),1,2)))
    result <- rep(sum(lengths(families)==1),nrow(m))
    names(result) <- rownames(m)
    for(k in unique(lengths(families))) {
        if(k==1) next
        f <- families[lengths(families)==k]
        weight <- score <- numeric(nrow(m))
        for(j in f) {
            v <- m[,j,drop=FALSE]
            n <- rowSums(v)
            weight <- weight+n
            score <- score+n*rowSums(((v+1)/(n+k))^2)
        }
        result <- result+length(f)*ifelse(weight==0,k,weight/score)
    }
    result
}

expectedENC <- function(x,code=NULL,method="auto",B=1999L,background=NULL) {
    a <- .test_counts(x,code)
    method <- match.arg(method,c("auto","wright","simulate"))
    if(method=="auto") method <- if(a$code==2 || !is.null(background)) "simulate" else "wright"
    if(method=="wright" && (a$code==2 || !is.null(background)))
        stop("The standard-code curve cannot use code 2 or custom weights.")
    m <- a$m
    j <- unlist(a$fam,use.names=FALSE)
    g <- .ratio(rowSums(m[,j[grepl("[CG]$",colnames(m)[j])],drop=FALSE]),rowSums(m[,j,drop=FALSE]))
    ex <- if(method=="simulate") encTest(m,a$code,background,B)$expected else 2+g+29/(g^2+(1-g)^2)
    obs <- .enc_matrix(m,a$code)
    data.frame(id=rownames(m),method=method,GC3s=g,ENC=obs,expected=ex,
               ratio=.ratio(ex-obs,ex),row.names=NULL)
}

calculateCAI <- function(x,reference="pooled",code=1L,pseudocount=0) {
    m <- codonCounts(x,code)
    ref <- if(identical(reference,"pooled")) m else codonCounts(reference,code)
    .cai(m,ref,code,pseudocount)
}
.cai <- function(m,ref,code,pseudocount) {
    if(!is.numeric(pseudocount)||length(pseudocount)!=1||!is.finite(pseudocount)||pseudocount<0)
        stop("Use a nonnegative pseudocount.")
    n <- colSums(ref)+pseudocount
    w <- rep(NA_real_,length(n))
    for(j in .families(m,code)) if(length(j)>1 && max(n[j])>0) w[j] <- n[j]/max(n[j])
    multi <- unlist(Filter(function(j)length(j)>1,.families(m,code)),use.names=FALSE)
    apply(m,1,function(v){
        j <- multi[v[multi]>0]
        if(!length(j)||anyNA(w[j])) return(NA_real_)
        exp(sum(v[j]*log(w[j]))/sum(v[j]))
    })
}

p2Components <- function(sequence) {
    s <- .dna(sequence)
    a <- t(vapply(s,function(v){
        if(grepl("[^ACGT]",v)) stop("Use unambiguous DNA.")
        cod <- extract_codons(v)
        vapply(c(WWC="^[AT]{2}C",WWT="^[AT]{2}T",SSC="^[GC]{2}C",SST="^[GC]{2}T"),
               function(p)sum(grepl(p,cod)),0)
    },numeric(4)))
    data.frame(id=names(s),a,WWY=a[,1]+a[,2],SSY=a[,3]+a[,4],
               P2=.ratio(a[,1]+a[,4],rowSums(a)),row.names=NULL)
}

codonPreference <- function(x,group=NULL,code=NULL,threshold=1.6) {
    a <- .test_counts(x,code)
    if(length(threshold)!=1 || !is.numeric(threshold) || !is.finite(threshold) || threshold<0)
        stop("Invalid threshold.")
    g <- .plot_group(group,nrow(a$m))
    do.call(rbind,lapply(levels(g),function(k){
        m <- a$m[g==k,,drop=FALSE]
        for(j in a$fam) {
            v <- m[,j,drop=FALSE]
            m[,j] <- length(j)*.ratio(v,rowSums(v))
        }
        m <- m[,unlist(a$fam,use.names=FALSE),drop=FALSE]
        high <- colSums(m>threshold,na.rm=TRUE)
        n <- colSums(is.finite(m))
        data.frame(group=k,codon=colnames(m),AA=unname(geneticCode(a$code)[colnames(m)]),
            observed=n,total=nrow(m),mean_RSCU=ifelse(n>0,colMeans(m,na.rm=TRUE),NA_real_),
            high=high,universal=high==nrow(m),row.names=NULL)
    }))
}

.summary_matrix <- function(x,metrics) {
    if(!is.null(x$concatenated)) x <- x$concatenated
    if(!is.null(x$summary)) x <- x$summary
    if(!is.data.frame(x) || !length(metrics) || !all(metrics %in% names(x)))
        stop("Supply an analysis with the requested metrics.")
    x[,metrics,drop=FALSE]
}
compareCUB <- function(x,group,metrics=c("GC3","GC3s","ENC","P2"),method="auto",
                       block=NULL,B=1999L,adjust="BH") {
    cubGroupTest(.summary_matrix(x,metrics),group,method,block,B,adjust)
}

strandAnalysis <- function(x,strand=NULL,metrics=c("GC3","GC3s","ENC","P2")) {
    if(!is.null(x$gene_summary)) {
        if(is.null(strand)) strand <- x$gene_summary$strand
        x <- x$gene_summary
    }
    m <- .summary_matrix(x,metrics)
    if(length(strand)!=nrow(m)||!all(strand %in% c("+","-")))
        stop("Supply a verified + or - strand per row.")
    do.call(rbind,lapply(unique(strand),function(k) {
        a <- m[strand==k,,drop=FALSE]
        data.frame(strand=k,metric=metrics,n=colSums(is.finite(as.matrix(a))),
            mean=vapply(a,function(z)if(any(is.finite(z))) mean(z,na.rm=TRUE) else NA_real_,0),
            sd=vapply(a,stats::sd,0,na.rm=TRUE),row.names=NULL)
    }))
}

sensitivityAnalysis <- function(x,code=NULL) {
    a <- .test_counts(x,code)
    base <- .enc_matrix(a$m,a$code)
    sun <- .sun_enc(a$m,a$code)
    data.frame(id=rownames(a$m),wright=base,sun=sun,difference=sun-base,row.names=NULL)
}

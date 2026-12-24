# Synonymous families, count-weighted entropy and homozygosity.
.families <- function(m,code) split(seq_len(ncol(m)),geneticCode(code)[colnames(m)])
get_rscu <- function(seqs,code=1L) {
    m <- codonCounts(seqs,code)
    for(j in .families(m,code)) {
        a <- m[,j,drop=FALSE]
        m[,j] <- .ratio(a,rowSums(a))*length(j)
    }
    m
}

rusc_seq <- function(seq,code=1L) {
    if(length(seq)!=1) stop("Expected one sequence.")
    m <- codonCounts(seq,code)
    data.frame(codon=colnames(m),AA=unname(geneticCode(code)[colnames(m)]),
               n_codon=as.numeric(m),rscu=as.numeric(get_rscu(seq,code)))
}

get_GC3s <- function(gene_seqs,code=1L) {
    m <- codonCounts(gene_seqs,code)
    idx <- unlist(Filter(function(j)length(j)>1,.families(m,code)),use.names=FALSE)
    a <- m[,idx,drop=FALSE]
    .ratio(rowSums(a[,grepl("[CG]$",colnames(a)),drop=FALSE]),rowSums(a))
}

get_ENC <- function(gene_seqs,code=1L) .enc_matrix(codonCounts(gene_seqs,code),code)
.enc_matrix <- function(m,code) {
    fam <- .families(m,code)
    k <- lengths(fam)
    # Stratified homozygosity estimate. Require observations in each size class.
    apply(m,1,function(v) {
        result <- sum(k==1)
        for(size in unique(k[k>1])) {
            groups <- fam[k==size]
            Fhat <- vapply(groups,function(j) {
                n <- sum(v[j])
                if(n<2) return(NA_real_)
                sum(v[j]*(v[j]-1))/(n*(n-1))
            },0.0)
            if(all(is.na(Fhat))) return(NA_real_)
            result <- result+length(groups)/max(1/size,mean(Fhat,na.rm=TRUE))
        }
        result
    })
}
ComputeNEC <- function(cds,code=1L) get_ENC(cds,code)
get_encGC3 <- function(seqs,code=1L) {
    x <- .dna(seqs)
    data.frame(id=names(x),ENC=get_ENC(x,code),GC3s=get_GC3s(x,code),row.names=NULL)
}
codonEntropy <- function(x,code=1L) {
    m <- codonCounts(x,code)
    fam <- Filter(function(j)length(j)>1,.families(m,code))
    t(apply(m,1,function(v){
        n <- h <- hn <- 0
        for(j in fam){
            a <- v[j]
            if(!sum(a)) next
            p <- a[a>0]/sum(a)
            b <- -sum(p*log2(p))*sum(a)
            n <- n+sum(a)
            h <- h+b
            hn <- hn+b/log2(length(j))
        }
        c(entropy=.ratio(h,n),SCUO=1-.ratio(hn,n))
    }))
}

cubit <- function(x=NULL, file=NULL, accession=NULL, code=1L, invalid=c("error","exclude"),
                  genes=NULL, analysis="both", genome_type=if(code==2) "mitochondrial" else "other",
                  gene_matching="auto", allow_partial=FALSE, omit_first=FALSE,
                  infer_missing=FALSE, reference="auto", genomes=NULL,
                  min_identity=0.75, approved=NULL) {
    if(!is.null(genes)) {
        mode <- match.arg(analysis,c("both","separate","concatenated"))
        res <- extractGenes(genes,accession,x,file,code,genome_type,gene_matching,
                            allow_partial,omit_first,infer_missing,reference,genomes,min_identity,approved)
        res$code <- code
        res$analysis <- mode
        if(any(!res$quality$included))
            warning("Incomplete panel. See $gene_coverage and $quality for exclusions.",call.=FALSE)
        if(!length(res$retained)) return(res)
        if(mode!="concatenated") res$separate <- lapply(res$genes,cubit,code=code)
        if(mode!="separate") {
            res$combined_sequence <- concatenateGenes(res$genes,code)
            res$concatenated <- cubit(res$combined_sequence,code=code)
        }
        return(res)
    }
    if(infer_missing || !is.null(approved) || !is.null(genomes))
        stop("Specify genes for the gene selection workflow.")
    invalid <- match.arg(invalid)
    if(sum(!vapply(list(x,file,accession),is.null,logical(1)))!=1) stop("Supply x, file or accession.")
    if(!is.null(file)) x <- readFASTA(file)
    if(!is.null(accession)) x <- unlist(get_seq(accession))
    x <- .dna(x)
    q <- validateCDS(x,code)
    if(any(q$status!="ok") && invalid=="error") stop("Failed quality checks. See validateCDS or set invalid='exclude'.")
    x <- x[q$status=="ok"]
    if(!length(x)) stop("No valid sequences.")
    aa <- geneticCode(code)
    # Remove a terminal stop consistently from the descriptive summaries.
    z <- vapply(x,function(s) {
        if(aa[substring(s,nchar(s)-2)]=="*") substr(s,1,nchar(s)-3) else s
    },"")
    stats <- data.frame(composition(z),get_encGC3(z,code)[,-1],codonEntropy(z,code),
                        get_pr2(z)[,-1],P2=get_p2(z),row.names=NULL)
    list(summary=stats,quality=q,counts=codonCounts(z,code),rscu=get_rscu(z,code),
         dinucleotide=dinucl_oddratio(z),code=code)
}

enc_ratio <- function(seqs) {
    tab <- get_encGC3(seqs)
    g <- tab$GC3s
    expected <- 2+g+29/(g^2+(1-g)^2)
    (expected-tab$ENC)/expected
}
encratio_tab <- function(seqs) data.frame(id=names(.dna(seqs)),ratio=enc_ratio(seqs))

# Descriptive CAI requires a declared reference subset.
get_cai.enc <- function(species_seq,exp_genes,code=1L) {
    a <- codonCounts(species_seq,code)
    ref <- a[exp_genes,,drop=FALSE]
    if(!nrow(ref)||anyNA(ref)) stop("Specify a nonempty reference subset.")
    n <- colSums(ref)
    w <- rep(NA_real_,length(n))
    for(j in .families(a,code)) {
        if(length(j)>1 && max(n[j])>0) w[j] <- n[j]/max(n[j])
    }
    multi <- unlist(Filter(function(j)length(j)>1,.families(a,code)),use.names=FALSE)
    cai <- apply(a,1,function(v){
        j <- multi[v[multi]>0]
        if(!length(j)||anyNA(w[j])) return(NA_real_)
        exp(sum(v[j]*log(w[j]))/sum(v[j]))
    })
    data.frame(Gene=rownames(a),CAI=cai,ENC=get_ENC(species_seq,code),row.names=NULL)
}
cai_seqs <- function(seqs,exp_genes,code=1L) lapply(seqs,get_cai.enc,exp_genes=exp_genes,code=code)

rscu2p2 <- function(df) {
    s <- toupper(df$codon)
    n <- df$n_codon
    cat <- c(WWC="[AT][AT]C",SST="[GC][GC]T",WWT="[AT][AT]T",
             SSC="[GC][GC]C",WWY="[AT][AT][CT]",SSY="[GC][GC][CT]")
    v <- vapply(cat,function(pattern){
        j <- grepl(pattern,s)&n>0
        if(any(j)) stats::weighted.mean(df$rscu[j],n[j]) else NA_real_
    },0.0)
    names(v) <- paste0(names(v),"_avg_rscu")
    num <- sum(n[grepl("[AT][AT]C|[GC][GC]T",s)])
    den <- sum(n[grepl("[AT][AT][CT]|[GC][GC][CT]",s)])
    data.frame(as.list(v),P2=.ratio(num,den))
}

# Retain the old entry point for scripts that attach the renamed package.
CUBiT <- function(...) cubit(...)

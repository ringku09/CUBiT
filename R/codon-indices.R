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

get_ENC <- function(gene_seqs,code=1L,method="wright") {
    m <- codonCounts(gene_seqs,code)
    if(match.arg(method,c("wright","sun"))=="sun") .sun_enc(m,code) else .enc_matrix(m,code)
}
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
                  min_identity=0.75, approved=NULL, quality_control=TRUE,
                  statistical_tests=FALSE, sensitivity=FALSE, B=1999L) {
    meta <- NULL
    auto <- identical(code,"auto")
    default_code <- missing(code)
    if(!is.null(accession) && (auto || identical(genes,"all"))) {
        if(!is.null(x)||!is.null(file)) stop("Supply one input.")
        x <- fetchNCBI(accession,"gb",metadata=TRUE)
        accession <- NULL
    }
    if(inherits(x,"cubit_records")) {
        meta <- x$metadata
        if(default_code || auto) code <- detectGeneticCode(x)
        .check_table(x,code)
        if(infer_missing && is.null(genomes)) genomes <- x$genomes
        x <- if(is.null(genes)) unlist(x$cds) else x$cds
    } else if(auto) code <- detectGeneticCode(if(is.null(file)) x else readFASTA(file))
    if(!is.null(genes)) {
        mode <- match.arg(analysis,c("both","separate","concatenated"))
        res <- extractGenes(genes,accession,x,file,code,genome_type,gene_matching,
                            allow_partial,omit_first,infer_missing,reference,genomes,min_identity,approved)
        res$code <- code
        res$analysis <- mode
        res$metadata <- meta
        z <- res$valid_genes
        if(length(z)) {
            a <- res$quality[res$quality$status %in% c("ok","approved"),c("accession","gene","strand")]
            res$gene_summary <- data.frame(a,cubit(z,code=code)$summary,row.names=NULL)
        }
        if(any(!res$quality$included))
            warning("Incomplete panel. See $gene_coverage and $quality for exclusions.",call.=FALSE)
        if(!length(res$retained)) return(res)
        if(mode!="concatenated") res$separate <- lapply(res$genes,cubit,code=code,
            statistical_tests=statistical_tests && mode=="separate",
            sensitivity=sensitivity && mode=="separate",B=B)
        if(mode!="separate") {
            res$combined_sequence <- concatenateGenes(res$genes,code)
            res$concatenated <- cubit(res$combined_sequence,code=code,
                statistical_tests=statistical_tests,sensitivity=sensitivity,B=B)
            res$tests <- res$concatenated$tests
            res$sensitivity <- res$concatenated$sensitivity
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
    q <- if(quality_control) sequenceQC(x,code) else validateCDS(x,code)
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
    out <- list(summary=stats,quality=q,counts=codonCounts(z,code),rscu=get_rscu(z,code),
         dinucleotide=dinucl_oddratio(z),code=code,metadata=meta,p2=p2Components(z))
    if(statistical_tests) out$tests <- list(global=globalBiasTest(out,B=B),
        pr2=pr2Test(out),enc=encTest(out,B=B))
    if(sensitivity) out$sensitivity <- sensitivityAnalysis(out)
    out
}

enc_ratio <- function(seqs,code=NULL,method="auto",B=1999L,background=NULL) {
    a <- expectedENC(seqs,code,method,B,background)
    stats::setNames(a$ratio,a$id)
}
encratio_tab <- function(seqs,code=NULL,method="auto",B=1999L,background=NULL)
    expectedENC(seqs,code,method,B,background)[c("id","ratio")]

# Descriptive CAI requires a declared reference subset.
get_cai.enc <- function(species_seq,exp_genes,code=1L,pseudocount=0) {
    a <- codonCounts(species_seq,code)
    ref <- a[exp_genes,,drop=FALSE]
    if(!nrow(ref)||anyNA(ref)) stop("Specify a nonempty reference subset.")
    cai <- .cai(a,ref,code,pseudocount)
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

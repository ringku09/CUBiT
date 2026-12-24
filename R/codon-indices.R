# Synonymous families, count-weighted entropy and homozygosity.
#' Index synonymous columns by amino acid
#' @noRd
.families <- function(m,code) split(seq_len(ncol(m)),geneticCode(code)[colnames(m)])
#' Calculate relative synonymous codon usage within each family
#'
#' @details Divide each count by its family mean. RSCU above one indicates
#'   above-average usage within that family. Unobserved families yield NA without smoothing.
#' @param seqs Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @param pseudocount Nonnegative addition to each codon before computing family means.
#' @param include_stops Include valid terminal stops as a separate family.
#' @return A matrix of relative synonymous codon usage (RSCU) by sample and sense
#'   codon.
#' @references Sharp PM, Tuohy TM and Mosurski KR (1986). Codon usage in yeast.
#'   Nucleic Acids Research 14, 5125-5143.
#' @seealso \code{\link{rusc_seq}}, \code{\link{codonPreference}},
#'   \code{\link{codonCounts}}, \code{\link{codonEntropy}}
#' @family codon indices
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' get_rscu(dna)
get_rscu <- function(seqs,code=1L,pseudocount=0,include_stops=FALSE) {
    if(!is.numeric(pseudocount)||length(pseudocount)!=1L||!is.finite(pseudocount)||pseudocount<0)
        stop("Use a nonnegative pseudocount.")
    m <- codonCounts(seqs,code)
    if(include_stops) {
        aa <- geneticCode(code)
        stops <- names(aa)[aa=="*"]
        s <- .dna(seqs)
        v <- outer(substring(s,nchar(s)-2),stops,"==")*1
        colnames(v) <- stops
        m <- cbind(m,v)[,names(aa),drop=FALSE]
    }
    m <- m+pseudocount
    for(j in .families(m,code)) {
        a <- m[,j,drop=FALSE]
        m[,j] <- .ratio(a,rowSums(a))*length(j)
    }
    m
}

#' Return one sequence’s codons, amino acids, counts and RSCU
#'
#' @param seq One coding sequence.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return A table with codon, amino acid, count and RSCU.
#' @seealso \code{\link{get_rscu}}, \code{\link{codonPreference}},
#'   \code{\link{codonCounts}}, \code{\link{codonEntropy}}
#' @family codon indices
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' rusc_seq(dna[1])
rusc_seq <- function(seq,code=1L) {
    if(length(seq)!=1) stop("Expected one sequence.")
    m <- codonCounts(seq,code)
    data.frame(codon=colnames(m),AA=unname(geneticCode(code)[colnames(m)]),
               n_codon=as.numeric(m),rscu=as.numeric(get_rscu(seq,code)))
}

#' Calculate GC at third positions in multi-codon families
#'
#' @param gene_seqs Vector of oriented coding DNA strings.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return A vector of GC fractions among codons in multi-codon families.
#' @seealso \code{\link{get_rscu}}, \code{\link{rusc_seq}}, \code{\link{get_ENC}},
#'   \code{\link{ComputeNEC}}
#' @family codon indices
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' get_GC3s(dna)
get_GC3s <- function(gene_seqs,code=1L) {
    m <- codonCounts(gene_seqs,code)
    idx <- unlist(Filter(function(j)length(j)>1,.families(m,code)),use.names=FALSE)
    a <- m[,idx,drop=FALSE]
    .ratio(rowSums(a[,grepl("[CG]$",colnames(a)),drop=FALSE]),rowSums(a))
}

#' Estimate effective number of codons by degeneracy class
#'
#' @details The Wright-style estimate averages unbiased homozygosity within each
#'   degeneracy class, bounded below by the reciprocal of class size. Missing
#'   classes give NA. The Sun-style option splits families by the first two bases,
#'   adds unit pseudocounts, weights by observed frequency and assigns full
#'   diversity to absent classes.
#' @param gene_seqs Vector of oriented coding DNA strings.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @param method Choose "wright" or "sun".
#' @return One effective number of codons (ENC) per sequence.
#' @references Wright F (1990). The effective number of codons used in a gene. Gene
#'   87, 23-29. Sun X, Yang Q and Xia X (2013). An improved implementation of
#'   effective number of codons (Nc). Molecular Biology and Evolution 30, 191-196.
#' @seealso \code{\link{ComputeNEC}}, \code{\link{expectedENC}},
#'   \code{\link{enc_ratio}}, \code{\link{encratio_tab}}
#' @family codon indices
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' get_ENC(dna)
get_ENC <- function(gene_seqs,code=1L,method="wright") {
    m <- codonCounts(gene_seqs,code)
    if(match.arg(method,c("wright","sun"))=="sun") .sun_enc(m,code) else .enc_matrix(m,code)
}
#' Estimate ENC from family homozygosity by degeneracy class
#' @noRd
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
#' Calculate effective number of codons using get_ENC
#'
#' @details The Wright-style estimate averages unbiased homozygosity within each
#'   degeneracy class, bounded below by the reciprocal of class size. Missing
#'   classes give NA. The Sun-style option splits families by the first two bases,
#'   adds unit pseudocounts, weights by observed frequency and assigns full
#'   diversity to absent classes.
#' @param cds In-frame coding sequences.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return The default ENC estimate from get_ENC() for each sequence.
#' @references Wright F (1990). The effective number of codons used in a gene. Gene
#'   87, 23-29. Sun X, Yang Q and Xia X (2013). An improved implementation of
#'   effective number of codons (Nc). Molecular Biology and Evolution 30, 191-196.
#' @seealso \code{\link{get_ENC}}, \code{\link{expectedENC}},
#'   \code{\link{enc_ratio}}, \code{\link{encratio_tab}}
#' @family codon indices
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' ComputeNEC(dna)
ComputeNEC <- function(cds,code=1L) get_ENC(cds,code)
#' Pair ENC and synonymous third-position GC measurements
#'
#' @details The Wright-style estimate averages unbiased homozygosity within each
#'   degeneracy class, bounded below by the reciprocal of class size. Missing
#'   classes give NA. The Sun-style option splits families by the first two bases,
#'   adds unit pseudocounts, weights by observed frequency and assigns full
#'   diversity to absent classes.
#' @param seqs Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return A data frame with id, ENC and GC3s.
#' @references Wright F (1990). The effective number of codons used in a gene. Gene
#'   87, 23-29. Sun X, Yang Q and Xia X (2013). An improved implementation of
#'   effective number of codons (Nc). Molecular Biology and Evolution 30, 191-196.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{expectedENC}}, \code{\link{enc_ratio}}
#' @family codon indices
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' get_encGC3(dna)
get_encGC3 <- function(seqs,code=1L) {
    x <- .dna(seqs)
    data.frame(id=names(x),ENC=get_ENC(x,code),GC3s=get_GC3s(x,code),row.names=NULL)
}
#' Calculate within-family entropy and SCUO
#'
#' @details SCUO is one minus the weighted mean of family entropy divided by log2 of
#'   the family size. Singletons are excluded.
#' @param x Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return A matrix of count-weighted entropy in bits and synonymous codon usage
#'   order (SCUO).
#' @seealso \code{\link{get_rscu}}, \code{\link{rusc_seq}},
#'   \code{\link{codonPreference}}, \code{\link{codonCounts}}
#' @family codon indices
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' codonEntropy(dna)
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

#' Validate coding sequences and return counts, indices and QC results
#'
#' @importFrom utils head tail combn
#' @details Use coding DNA for direct sequence input. A complete genome requires
#'   annotated CDS features. The all-gene panel and automatic code detection use
#'   GenBank for accession input. Individual passing genes appear in gene_summary
#'   even if a sample fails the complete panel. Both mode runs optional tests on
#'   concatenated sequences. Separate mode tests each gene in complete panels. Set a
#'   seed before simulation. A departure from uniform codon usage cannot establish
#'   selection.
#' @param x Coding sequences, a readGenBank result or, for gene selection, a named
#'   list of annotated CDS vectors by sample.
#' @param file Path to a FASTA file.
#' @param accession One or more NCBI nucleotide accessions. Supply only one input
#'   source.
#' @param code Translation table ID or named 64-codon map as in geneticCode(). Use "auto" with consistent transl_table
#'   annotations. Imported records default to detection.
#' @param invalid Stop on invalid sequences or exclude them and retain the QC
#'   record.
#' @param genes Gene names in the desired order. Use "all" for the 13 vertebrate
#'   mitochondrial protein-coding genes.
#' @param analysis One of both, separate or concatenated. Only used when genes are
#'   selected.
#' @param genome_type Use "mitochondrial" for vertebrate aliases or "other" for
#'   general case normalization.
#' @param gene_matching Use auto for aliases and product names or exact for
#'   case-sensitive symbols.
#' @param allow_partial Allow records explicitly marked partial if they pass frame
#'   and sequence checks.
#' @param omit_first Drop the initial triplet of each selected coding sequence.
#' @param infer_missing Search missing genes in the vertebrate mitochondrial target
#'   genome. Off by default.
#' @param reference Use "auto", donor IDs or a separate named list of reference CDS
#'   records.
#' @param genomes Named DNA character vector of complete vertebrate mitochondrial
#'   genomes, indexed by target ID.
#' @param min_identity Minimum nucleotide identity fraction over the ungapped
#'   comparison.
#' @param approved Explicitly reviewed candidates, identified as
#'   accession:canonical_gene. Only review status is eligible.
#' @param quality_control Include additional quality fields for ordinary CDS input.
#'   Mandatory validation and panel checks always run.
#' @param statistical_tests Run global, fourfold PR2 and conditional ENC tests.
#' @param sensitivity Compare two ENC estimators.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @return A list with summary, quality, counts, rscu, dinucleotide, p2 and code.
#'   With gene selection, inspect gene_summary, quality and retained before using
#'   separate or concatenated results. Optional tests and sensitivity are attached
#'   to the analysis.
#' @seealso \code{\link{CUBiT}}, \code{\link{exportCUB}}, \code{\link{cubitReport}}
#' @family codon indices
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' fit <- cubit(dna)
#' fit$summary
#' samples <- list(a = c(COI = "ATGGCCTAA", cytb = "ATGAACTAA"),
#'                 b = c(COX1 = "ATGGCTTAG", CYTB = "ATGTTTTAG"))
#' p <- cubit(samples, genes = c("COX1", "CYTB"), code = 2)
#' p$gene_coverage
cubit <- function(x=NULL, file=NULL, accession=NULL, code=1L, invalid=c("error","exclude"),
                  genes=NULL, analysis="both", genome_type=if(.table_id(code,2)) "mitochondrial" else "other",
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
    out$summary$GC4d <- unname(get_GC4d(out))
    out$amino_acids <- aminoAcidUsage(out)
    if(statistical_tests) out$tests <- list(global=globalBiasTest(out,B=B),
        pr2=pr2Test(out),enc=encTest(out,B=B))
    if(sensitivity) out$sensitivity <- sensitivityAnalysis(out)
    out
}

#' Calculate the fractional deviation from expected ENC under the chosen genetic
#'   code
#'
#' @details Auto uses the Wright curve 2 + s + 29 / (s^2 + (1 - s)^2) with s equal
#'   to GC3s for codes 1 and 11. Code 2 or custom weights use simulation conditional
#'   on amino acid totals. Synonyms are equally likely by default. The ratio is
#'   (expected - observed) / expected. This contrast alone cannot identify natural
#'   selection.
#' @param seqs Coding sequences, a cubit result with counts or a raw count matrix
#'   with one column per sense codon.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @param method Use "auto", "wright" or "simulate".
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param background Fixed positive weights named for every sense codon, normalized
#'   within each family. Default is uniform.
#' @return Named numeric vector of relative ENC shortfalls.
#' @references Wright F (1990). The effective number of codons used in a gene. Gene
#'   87, 23-29.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{expectedENC}}, \code{\link{encratio_tab}}
#' @family codon indices
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' enc_ratio(dna)
enc_ratio <- function(seqs,code=NULL,method="auto",B=1999L,background=NULL) {
    a <- expectedENC(seqs,code,method,B,background)
    stats::setNames(a$ratio,a$id)
}
#' Attach sequence identifiers to ENC deviations
#'
#' @details Auto uses the Wright curve 2 + s + 29 / (s^2 + (1 - s)^2) with s equal
#'   to GC3s for codes 1 and 11. Code 2 or custom weights use simulation conditional
#'   on amino acid totals. Synonyms are equally likely by default. The ratio is
#'   (expected - observed) / expected. This contrast alone cannot identify natural
#'   selection.
#' @param seqs Coding sequences, a cubit result with counts or a raw count matrix
#'   with one column per sense codon.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @param method Use "auto", "wright" or "simulate".
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param background Fixed positive weights named for every sense codon, normalized
#'   within each family. Default is uniform.
#' @return A table with sequence identifiers and ENC shortfalls.
#' @references Wright F (1990). The effective number of codons used in a gene. Gene
#'   87, 23-29.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{expectedENC}}, \code{\link{enc_ratio}}
#' @family codon indices
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' encratio_tab(dna)
encratio_tab <- function(seqs,code=NULL,method="auto",B=1999L,background=NULL)
    expectedENC(seqs,code,method,B,background)[c("id","ratio")]

# Descriptive CAI requires a declared reference subset.
#' Calculate CAI relative to a declared reference subset and report ENC
#'
#' @details The codon adaptation index is the geometric mean of relative synonymous
#'   weights. Each weight divides a reference count by the maximum for its family.
#'   Singletons are excluded. Without smoothing, absent families give NA and unseen
#'   codons in represented families give zero. A pooled reference describes
#'   similarity to that pool.
#' @param species_seq Coding sequence vector with reference sequences included.
#' @param exp_genes Explicit names or row indices of the reference subset.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @param pseudocount Nonnegative amount added to every pooled reference count.
#' @return A data frame of gene identifiers, CAI and ENC.
#' @references Sharp PM and Li WH (1987). The codon adaptation index. Nucleic Acids
#'   Research 15, 1281-1295.
#' @seealso \code{\link{calculateCAI}}, \code{\link{cai_seqs}},
#'   \code{\link{plotCAI}}
#' @family codon indices
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' get_cai.enc(dna, 1:3)
get_cai.enc <- function(species_seq,exp_genes,code=1L,pseudocount=0) {
    a <- codonCounts(species_seq,code)
    ref <- a[exp_genes,,drop=FALSE]
    if(!nrow(ref)||anyNA(ref)) stop("Specify a nonempty reference subset.")
    cai <- .cai(a,ref,code,pseudocount)
    data.frame(Gene=rownames(a),CAI=cai,ENC=get_ENC(species_seq,code),row.names=NULL)
}
#' Summarize CAI and ENC for each sequence group
#'
#' @param seqs List of coding sequence vectors, one vector per group.
#' @param exp_genes Explicit names or row indices of the reference subset.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return A list of CAI and ENC tables in input group order.
#' @seealso \code{\link{calculateCAI}}, \code{\link{get_cai.enc}},
#'   \code{\link{plotCAI}}
#' @family codon indices
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' cai_seqs(list(group1 = dna, group2 = rev(dna)), exp_genes = 1:2)
cai_seqs <- function(seqs,exp_genes,code=1L) lapply(seqs,get_cai.enc,exp_genes=exp_genes,code=code)

#' Summarize weighted usage by P2 category
#'
#' @details P2 = (WWC + SST) / (WWY + SSY), where W means A or T, S means G or C and
#'   Y means C or T. A zero denominator gives NA.
#' @param df A rusc_seq table with codon, n_codon and rscu columns.
#' @return A one-row table of weighted RSCU summaries and count-based P2.
#' @seealso \code{\link{p2Components}}, \code{\link{get_p2}}, \code{\link{plotP2}}
#' @family codon indices
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' rscu2p2(rusc_seq(dna[1]))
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
#' Compatibility wrapper forwarding all arguments to cubit()
#'
#' @rdname cubit-legacy
#' @details Retained for older scripts. Use cubit() in new analyses.
#' @param ... Arguments passed to cubit().
#' @return The result returned by cubit().
#' @seealso \code{\link{cubit}}, \code{\link{exportCUB}}, \code{\link{cubitReport}}
#' @family codon indices
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' CUBiT(dna)$summary
CUBiT <- function(...) cubit(...)

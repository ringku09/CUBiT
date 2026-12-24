#' Restore explicit zero stop columns for packages requiring all 64 triplets
#' @noRd
.full_counts <- function(a) {
    if(length(a$code)!=1L) stop("This integration requires a numeric table ID.")
    if(any(a$m>.Machine$integer.max)) stop("Counts exceed integer range.")
    m <- matrix(0L,nrow(a$m),64,dimnames=list(rownames(a$m),sort(names(geneticCode(a$code)))))
    m[,colnames(a$m)] <- as.integer(a$m)
    m
}

#' Calculate additional indices with the optional coRdon package
#'
#' @inheritParams get_GC4d
#' @param alt_init Use the coRdon alternative initiation convention. Defaults to FALSE.
#' @param indices One or more of MILC, B, ENCprime, MCB, ENC, SCUO, MELP, E,
#'   GCB, CAI or Fop. The last five require a reference.
#' @param reference Optional vector of reference sample IDs. For GCB these are
#'   the seed genes. Other reference-based methods use one subset.
#' @details Requires coRdon from Bioconductor. CDS counts are passed in
#'   alphabetical codon order with stop counts set to zero. With alt_init enabled, coRdon groups alternative start
#'   codons with methionine across the count table, without positional information. Failure of a method raises an error.
#' @return Named list of vectors or matrices in input order. The coRdon version
#'   is recorded in the engine_version attribute. Undefined estimates may occur.
#' @family statistical integrations
#' @export
#' @examples
#' if (requireNamespace("coRdon", quietly=TRUE)) {
#'   aa <- geneticCode()
#'   s <- paste(names(aa)[aa!="*"], collapse="")
#'   coRdonIndices(c(a=s,b=paste0(s,"GCTGCT")), "MILC")
#' }
coRdonIndices <- function(x,indices=c("MILC","B","ENCprime","MCB"),reference=NULL,code=NULL,alt_init=FALSE) {
    if(!requireNamespace("coRdon",quietly=TRUE)) stop("Install coRdon from Bioconductor.")
    a <- .test_counts(x,code)
    m <- .full_counts(a)
    methods <- list(MILC=coRdon::MILC,B=coRdon::B,ENCprime=coRdon::ENCprime,
        MCB=coRdon::MCB,ENC=coRdon::ENC,SCUO=coRdon::SCUO,MELP=coRdon::MELP,
        E=coRdon::E,GCB=coRdon::GCB,CAI=coRdon::CAI,Fop=coRdon::Fop)
    if(!is.character(indices)||!length(indices)||anyDuplicated(indices)||
       !all(indices %in% names(methods))) stop("Choose distinct supported indices.")
    if(!is.null(reference) && (!length(reference)||anyDuplicated(reference)||
       !all(reference %in% rownames(m)))) stop("Unknown or duplicated reference IDs.")
    if(any(indices %in% c("MELP","E","GCB","CAI","Fop")) && is.null(reference))
        stop("Supply reference sample IDs for expression-related indices.")
    tab <- coRdon::codonTable(m)
    ans <- lapply(indices,function(k) {
        args <- list(tab,id_or_name2=as.character(a$code),alt.init=alt_init,stop.rm=TRUE)
        if(!is.null(reference)) {
            ref <- rownames(m) %in% reference
            if(k=="GCB") args$seed <- ref
            else if(!k %in% c("ENC","SCUO")) args$subsets <- list(reference=ref)
        }
        y <- do.call(methods[[k]],args)
        if(NROW(y)!=nrow(m)) stop("Unexpected row count from coRdon.")
        if(is.matrix(y)) rownames(y) <- rownames(m) else names(y) <- rownames(m)
        y
    })
    attr(ans,"engine_version") <- as.character(utils::packageVersion("coRdon"))
    stats::setNames(ans,indices)
}

#' Retrieve a fresh cubar codon table for a supported translation ID
#' @noRd
.cubar_table <- function(code) {
    if(!requireNamespace("cubar",quietly=TRUE)) stop("Install cubar for this method.")
    if(length(code)!=1L) stop("This integration requires a numeric table ID.")
    geneticCode(code)
    cubar::get_codon_table(as.character(code))
}

#' Examine codon and anticodon pairing and tRNA availability with cubar
#'
#' @param abundance Optional vector of measured tRNA levels named by amino
#'   acid and anticodon in cubar notation, for example Phe-GAA.
#' @param trna Optional named tRNA sequences with GtRNAdb-style headers for copy counts.
#' @param domain One of Eukarya, Bacteria or Archaea.
#' @param plot Include the pairing graphic.
#' @return List of pairs, abundance, optional codon weights and optional plot.
#' @details Uses cubar for the standard nuclear code only. The supplied pairing
#'   models do not represent vertebrate mitochondrial decoding.
#' @family statistical integrations
#' @export
#' @examples
#' if (requireNamespace("cubar", quietly=TRUE)) head(trnaProfile()$pairs)
trnaProfile <- function(abundance=NULL,trna=NULL,domain="Eukarya",plot=FALSE) {
    domain <- match.arg(domain,c("Eukarya","Bacteria","Archaea"))
    tab <- .cubar_table(1L)
    if(!is.null(trna)) {
        if(!is.null(abundance)||!length(trna)||is.null(names(trna))||
           !all(grepl("tRNA-[A-Za-z]+-[A-Z]{3}-[0-9]",names(trna))))
            stop("Supply only tRNAs with annotated headers or named abundances.")
        abundance <- cubar::extract_trna_gcn(trna)
    }
    pairs <- cubar::ca_pairs(tab,domain)
    if(plot) {
        .data <- NULL
        if(!requireNamespace("ggplot2",quietly=TRUE)) stop("Install ggplot2 for pairing plots.")
        graph <- ggplot2::ggplot(as.data.frame(pairs),
            ggplot2::aes(x=.data$codon,y=.data$anticodon,colour=.data$type)) +
            ggplot2::geom_point(size=2.4) +
            ggplot2::facet_wrap(~amino_acid,scales="free",ncol=4) +
            ggplot2::labs(x="Codon",y="Anticodon",colour="Pairing") +
            ggplot2::theme_minimal()
    }
    weights <- NULL
    if(!is.null(abundance)) {
        if(!is.numeric(abundance)||is.null(names(abundance))||anyDuplicated(names(abundance))||
           any(!is.finite(abundance)|abundance<0)||!any(abundance>0)||
           !all(grepl("^[A-Za-z]+-[ACGT]{3}$",names(abundance))))
            stop("Check tRNA names and nonnegative levels.")
        weights <- cubar::est_trna_weight(abundance,tab,domain)
        if(any(!is.finite(weights$w))||!any(weights$ac_level>0))
            stop("Insufficient matching tRNA levels.")
    }
    list(pairs=pairs,abundance=abundance,weights=weights,plot=if(plot) graph)
}

#' Test codon associations with a measured gene score using cubar
#'
#' @inheritParams get_GC4d
#' @param score Named numeric measurements, one per gene.
#' @param level Fit within "subfam" blocks or "amino_acid" families.
#' @param fdr False discovery rate cutoff for the model flag.
#' @return A cubar regression table with coefficients, p-values, q-values and flags.
#' @details Inspect model warnings and gene coverage. An association in a
#'   reference set does not demonstrate biological optimality.
#' @family statistical integrations
#' @export
#' @examples
#' if (requireNamespace("cubar", quietly=TRUE)) {
#'   set.seed(10)
#'   m <- matrix(sample(1:20, 20*61, TRUE),20,
#'     dimnames=list(letters[1:20],names(geneticCode())[geneticCode()!="*"]))
#'   head(codonAssociations(m, setNames(1:20, rownames(m))))
#' }
codonAssociations <- function(x,score,code=NULL,level="subfam",fdr=0.05) {
    a <- .test_counts(x,code)
    score <- .align_measure(score,rownames(a$m))
    if(length(score)<3||stats::sd(score)==0||length(fdr)!=1||!is.finite(fdr)||fdr<=0||fdr>=1)
        stop("Check score variation, sample size and FDR.")
    cubar::est_optimal_codons(.full_counts(a),.cubar_table(a$code),
        match.arg(level,c("subfam","amino_acid")),gene_score=score,fdr=fdr)
}

#' Measure deviation from proportionality with cubar
#'
#' @inheritParams get_GC4d
#' @param weights Positive availability weights named by sense codon.
#' @param level Compare within "subfam" blocks or "amino_acid" families.
#' @return Named geometric mean deviations for each sample. Unobserved families
#'   are ignored and samples without eligible families receive NA.
#' @family statistical integrations
#' @export
#' @examples
#' if (requireNamespace("cubar", quietly=TRUE)) {
#'   m <- codonCounts(c(a="GCTGCC",b="GCTGCT"))
#'   codonDeviation(m, setNames(rep(1,61),colnames(m)))
#' }
codonDeviation <- function(x,weights,code=NULL,level="subfam") {
    a <- .test_counts(x,code)
    w <- .align_measure(weights,colnames(a$m))
    if(any(w<=0)) stop("Weights must be positive.")
    v <- cubar::get_dp(.full_counts(a),w,.cubar_table(a$code),
                       match.arg(level,c("subfam","amino_acid")))
    v[!is.finite(v)] <- NA_real_
    stats::setNames(v,rownames(a$m))
}

#' Convert sense-codon counts to an annotated coRdon object
#'
#' @inheritParams get_GC4d
#' @param KO,COG Optional character vectors of KEGG orthology or COG labels
#'   named by sample ID. Supply NA for genes without an annotation.
#' @return A coRdon codonTable containing all 64 columns, with stops set to zero.
#' @details For downstream coRdon calls, supply the matching genetic code ID.
#' @family statistical integrations
#' @export
#' @examples
#' if (requireNamespace("coRdon", quietly=TRUE)) {
#'   tab <- coRdonTable(c(a="GCTGCC",b="GGTGGA"), KO=c(b="K00002",a="K00001"))
#'   coRdon::getKO(tab)
#' }
coRdonTable <- function(x,KO=NULL,COG=NULL,code=NULL) {
    if(!requireNamespace("coRdon",quietly=TRUE)) stop("Install coRdon from Bioconductor.")
    m <- .full_counts(.test_counts(x,code))
    align <- function(z) {
        if(!is.character(z)||is.null(names(z))||anyDuplicated(names(z))||
           !setequal(names(z),rownames(m))) stop("Match annotation names to all samples.")
        unname(z[rownames(m)])
    }
    tab <- coRdon::codonTable(m)
    if(!is.null(KO)) tab <- coRdon::setKO(tab,align(KO))
    if(!is.null(COG)) tab <- coRdon::setCOG(tab,align(COG))
    tab
}

#' Test annotated categories at one or more score thresholds with coRdon
#'
#' @param annotation Character vector with one category per gene, named by gene ID.
#' @param score Finite numeric scores named by the same gene IDs.
#' @param threshold Distinct cutoffs. Scores at or above each cutoff are selected.
#' @param adjust Multiple testing correction for each threshold.
#' @param plot Return an MA plot highlighting adjusted significance.
#' @return List with a coRdon contingency object, enrichment tables, optional
#'   multi-threshold matrix of log ratios and optional MA plot.
#' @details coRdon uses binomial tests. For overlapping gene sets use
#'   geneSetEnrichment with an explicit background instead.
#' @family statistical integrations
#' @export
#' @examples
#' if (requireNamespace("coRdon", quietly=TRUE)) {
#'   ann <- setNames(rep(c("K00001","K00002"),each=5),letters[1:10])
#'   z <- annotatedEnrichment(ann,setNames(1:10,names(ann)),c(3,6))
#'   z$matrix
#' }
annotatedEnrichment <- function(annotation,score,threshold,adjust="BH",plot=FALSE) {
    if(!requireNamespace("coRdon",quietly=TRUE)) stop("Install coRdon from Bioconductor.")
    id <- names(annotation)
    if(!is.character(annotation)||anyNA(annotation)||any(!nzchar(annotation))||
       is.null(id)||anyNA(id)||any(!nzchar(id))||anyDuplicated(id)||
       length(unique(annotation))<2L) stop("Supply at least two categories with unique gene IDs.")
    score <- .align_measure(score,id)
    if(!is.numeric(threshold)||!length(threshold)||any(!is.finite(threshold))||
       anyDuplicated(threshold)||any(threshold<=min(score)|threshold>max(score)))
        stop("Use distinct thresholds that split the observed scores.")
    tab <- coRdon::crossTab(unname(annotation),as.numeric(score),threshold=threshold)
    res <- coRdon::enrichment(tab,pAdjustMethod=adjust)
    list(table=tab,results=res,
         matrix=if(length(threshold)>1) coRdon::enrichMatrix(res,"M",replace.na=FALSE),
         plot=if(plot) coRdon::enrichMAplot(res,pvalue="padj"))
}

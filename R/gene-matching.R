# Mitochondrial aliases are applied only in the mitochondrial namespace.
#' Inspect curated mitochondrial gene symbols, aliases and products
#'
#' @param genome_type Use "mitochondrial" for vertebrate aliases or "other" for
#'   general case normalization.
#' @return A table of canonical symbols, aliases and product names.
#' @seealso \code{\link{extractGenes}}, \code{\link{concatenateGenes}},
#'   \code{\link{geneCoverage}}, \code{\link{plotGeneCoverage}}
#' @family gene matching tools
#' @export
#' @examples
#' head(geneDictionary())
geneDictionary <- function(genome_type="mitochondrial") {
    type <- match.arg(genome_type,c("mitochondrial","other"))
    if(type=="other") return(data.frame(gene=character(),alias=character(),product=character()))
    nd <- c("1","2","3","4","4L","5","6")
    genes <- c(paste0("ND",nd),"COX1","COX2","COX3","CYTB","ATP6","ATP8")
    products <- c(paste("NADH dehydrogenase subunit",nd),
                  paste("cytochrome c oxidase subunit",c("I","II","III")),
                  "cytochrome b","ATP synthase F0 subunit 6","ATP synthase F0 subunit 8")
    aliases <- c(lapply(nd,function(i) paste0("NAD",i)),
                 list(c("COI","CO1"),c("COII","CO2"),c("COIII","CO3"),
                      c("CYB","COB"),c("ATPase6","AT6"),c("ATPase8","AT8")))
    do.call(rbind,lapply(seq_along(genes),function(i) {
        a <- c(genes[i],aliases[[i]])
        data.frame(gene=genes[i],alias=c(a,paste0("MT-",a)),product=products[i])
    }))
}

#' Normalize punctuation and case in gene labels
#' @noRd
.symbol_key <- function(s) gsub("[-_.[:space:]]","",toupper(trimws(s)))
#' Resolve mitochondrial aliases or normalize letter case
#'
#' @param genes Gene symbols or aliases.
#' @param genome_type Use "mitochondrial" for vertebrate aliases or "other" for
#'   general case normalization.
#' @return A character vector of normalized symbols in input order.
#' @seealso \code{\link{extractGenes}}, \code{\link{concatenateGenes}},
#'   \code{\link{geneCoverage}}, \code{\link{plotGeneCoverage}}
#' @family gene matching tools
#' @export
#' @examples
#' normalizeGene(c("COI", "mt-co1", "cytb", "nad4l"))
normalizeGene <- function(genes, genome_type="mitochondrial") {
    d <- geneDictionary(genome_type)
    k <- .symbol_key(genes)
    hit <- match(k,.symbol_key(d$alias))
    ifelse(is.na(hit),toupper(trimws(genes)),d$gene[hit])
}

#' Check gene names against synonyms and product text
#'
#' @param symbol Gene symbols as supplied in annotations.
#' @param product Full product descriptions. Recognized mitochondrial descriptions
#'   provide supporting matches.
#' @param synonym Gene aliases separated by commas, semicolons or vertical bars.
#' @param genome_type Use "mitochondrial" for vertebrate aliases or "other" for
#'   general case normalization.
#' @param gene_matching Use auto for aliases and product names or exact for
#'   case-sensitive symbols.
#' @return A data frame with the assigned gene and matching method, including
#'   conflicting evidence.
#' @seealso \code{\link{extractGenes}}, \code{\link{concatenateGenes}},
#'   \code{\link{geneCoverage}}, \code{\link{plotGeneCoverage}}
#' @family gene matching tools
#' @export
#' @examples
#' matchGene("COI", product = "cytochrome b")
#' matchGene("cytb")
matchGene <- function(symbol, product=NA_character_, synonym=NA_character_,
                      genome_type="mitochondrial", gene_matching="auto") {
    mode <- match.arg(gene_matching,c("auto","exact"))
    d <- geneDictionary(genome_type)
    raw <- data.frame(symbol=as.character(symbol),product=as.character(product),
                      synonym=as.character(synonym),stringsAsFactors=FALSE)
    raw[is.na(raw)] <- ""
    if(mode=="exact") return(data.frame(raw,gene=raw$symbol,
        method=ifelse(nzchar(raw$symbol),"exact","unmatched")))
    products <- c(d$product,"cytochrome c oxidase subunit 1","cytochrome c oxidase subunit 2",
                  "cytochrome c oxidase subunit 3","ATP synthase subunit 6","ATP synthase subunit 8")
    ids <- c(d$gene,"COX1","COX2","COX3","ATP6","ATP8")
    if(!nrow(d)) products <- ids <- character()
    resolve <- function(v) {
        i <- match(.symbol_key(v),.symbol_key(d$alias))
        ifelse(is.na(i),toupper(trimws(v)),d$gene[i])
    }
    out <- lapply(seq_len(nrow(raw)),function(i) {
        s <- trimws(raw$symbol[i])
        mapped <- resolve(s)
        if(genome_type=="mitochondrial" && !mapped %in% d$gene) {
            full <- sub("CYTOCHROME OXIDASE","CYTOCHROME C OXIDASE",toupper(s))
            full <- sub("ATPASE SUBUNIT","ATP SYNTHASE SUBUNIT",full)
            candidate <- ids[match(.symbol_key(full),.symbol_key(products))]
            if(!is.na(candidate)) mapped <- candidate
        }
        syn <- resolve(strsplit(raw$synonym[i],"[,;|]")[[1]])
        prod <- ids[match(.symbol_key(raw$product[i]),.symbol_key(products))]
        choices <- unique(intersect(c(mapped,syn,prod),d$gene))
        if(length(choices)>1) return(c("","conflict"))
        if(!length(choices)) return(c(mapped,if(!nzchar(mapped)) "unmatched" else
                                        if(s==mapped) "exact" else "normalized"))
        g <- choices[1]
        method <- if(s==g) "exact" else if(.symbol_key(s)==g) "normalized" else
            if(mapped==g || g %in% syn) "synonym" else "product"
        c(g,method)
    })
    data.frame(raw,gene=vapply(out,"[","",1),method=vapply(out,"[","",2))
}

#' Extract a named qualifier from bracketed CDS headers
#' @noRd
.tag <- function(h,key) {
    pattern <- paste0(".*[[]",key,"=([^]]+)[]].*")
    ifelse(grepl(pattern,h),sub(pattern,"\\1",h),NA_character_)
}

#' Resolve gene labels and coordinates in a sample
#' @noRd
.features <- function(r,type,mode) {
    h <- names(r)
    if(!length(r)) return(NULL)
    if(is.null(h) || anyNA(h)) stop("Name each CDS with a gene or FASTA header.")
    s <- .tag(h,"gene")
    plain <- !grepl("[",h,fixed=TRUE)
    s[plain] <- h[plain]
    product <- .tag(h,"protein")
    product[is.na(product)] <- .tag(h,"product")[is.na(product)]
    d <- matchGene(s,product,.tag(h,"gene_synonym"),type,mode)
    loc <- .tag(h,"location")
    clean <- gsub("[<>]","",sub("^complement[(](.*)[)]$","\\1",loc))
    simple <- grepl("^[0-9]+[.][.][0-9]+$",clean)
    d$start <- as.numeric(ifelse(simple,sub("[.].*","",clean),NA))
    d$end <- as.numeric(ifelse(simple,sub(".*[.]","",clean),NA))
    d$strand <- ifelse(is.na(loc),NA_character_,ifelse(startsWith(loc,"complement"),"-","+"))
    d$location <- loc
    d$header <- h
    d$sequence <- unname(r)
    d
}

#' Check coding frame, partial annotations and terminal stops
#'
#' @details Table 2 permits terminal T, TA or AG fragments only with a matching TERM
#'   annotation. Partial annotations, frame offsets and internal stops require
#'   review.
#' @param sequence One DNA sequence in coding orientation.
#' @param header Original annotated CDS FASTA header.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid).
#' @param allow_partial Allow records explicitly marked partial if they pass frame
#'   and sequence checks.
#' @param omit_first Drop the initial triplet of each selected coding sequence.
#' @return A list with status, partial flag, raw length, removed stop and retained
#'   sequence.
#' @seealso \code{\link{extractGenes}}, \code{\link{concatenateGenes}},
#'   \code{\link{geneCoverage}}, \code{\link{plotGeneCoverage}}
#' @family gene matching tools
#' @export
#' @examples
#' validateGene("ATGGCTTA", "[transl_except=(pos:7..8,aa:TERM)]")
validateGene <- function(sequence, header="", code=2L, allow_partial=FALSE, omit_first=FALSE) {
    if(length(sequence)!=1L || length(header)!=1L || is.na(header)) stop("Expected one CDS and header.")
    aa <- geneticCode(code)
    s <- chartr("U","T",toupper(gsub("[[:space:]]","",sequence)))
    bp <- nchar(s)
    partial <- grepl("partial=|[<>]",header)
    terminal <- NA_character_
    result <- function(status) list(status=status,partial=partial,raw_bp=unname(bp),
        removed_stop=terminal,sequence=if(status=="ok") unname(s) else NA_character_)
    if(is.na(s) || bp<3 || grepl("[^ACGT]",s)) return(result("invalid DNA"))
    if(partial && !allow_partial) return(result("partial annotation"))
    if(grepl("codon_start=[23]",header)) return(result("frame offset"))
    rem <- bp %% 3
    if(rem) {
        tail <- substring(s,bp-rem+1)
        marker <- .terminal_exception(header,bp,rem)
        if(code!=2 || !tail %in% c("T","TA","AG") || !marker)
            return(result("unresolved incomplete triplet"))
        terminal <- tail
        s <- substr(s,1,bp-rem)
    } else if(aa[substring(s,bp-2)]=="*") {
        terminal <- substring(s,bp-2)
        s <- substr(s,1,bp-3)
    }
    if(!nzchar(s) || any(aa[extract_codons(s)]=="*")) return(result("empty or internal stop"))
    if(omit_first) s <- substring(s,4)
    result(if(nzchar(s)) "ok" else "no codons left")
}


#' Verify terminal exception coordinates in either orientation
#' @noRd
.terminal_exception <- function(header,bp,rem) {
    loc <- .tag(header,"location")
    span <- function(a,b) c(paste0(a,"..",b),if(a==b) as.character(a))
    positions <- span(bp-rem+1,bp)
    if(!is.na(loc)) {
        v <- as.numeric(regmatches(loc,gregexpr("[0-9]+",loc))[[1]])
        if(length(v)==2 && v[2]-v[1]+1==bp) {
            genomic <- if(startsWith(loc,"complement"))
                paste0("complement(",span(v[1],v[1]+rem-1),")") else span(v[2]-rem+1,v[2])
            positions <- c(positions,genomic)
        }
    }
    any(vapply(positions,function(p) grepl(paste0("(pos:",p,",aa:TERM)"),
        gsub("[[:space:]]","",header),fixed=TRUE),TRUE))
}

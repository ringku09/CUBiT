# Coding sequences are already oriented and in frame. Never silently trim bases.
#' Normalize DNA strings and check identifiers
#' @noRd
.dna <- function(x) {
    if (is.list(x)) x <- unlist(x)
    if (!is.character(x) || !length(x) || anyNA(x)) stop("Expected DNA strings.")
    x <- chartr("U","T",toupper(gsub("[[:space:]]","",x)))
    if (is.null(names(x))) names(x) <- paste0("seq",seq_along(x))
    if (anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))
        stop("Each sequence needs a unique identifier.")
    x
}

#' Import FASTA records with unique headers
#'
#' @param file Path or readable connection containing FASTA records.
#' @return A character vector named by the unique FASTA headers.
#' @seealso \code{\link{readGenBank}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_seq}}, \code{\link{get_taxinfo}}
#' @family sequence input tools
#' @export
#' @examples
#' f <- tempfile()
#' writeLines(c(">ND1", "ATGGCT", ">CYTB", "ATGCCC"), f)
#' readFASTA(f)
#' unlink(f)
readFASTA <- function(file) {
    z <- trimws(readLines(file,warn=FALSE))
    z <- z[nzchar(z) & !startsWith(z,";")]
    h <- which(startsWith(z,">"))
    if (!length(h) || h[1]!=1) stop("Missing FASTA header.")
    id <- trimws(sub("^>","",z[h]))
    z[h] <- ""
    values <- vapply(split(z,findInterval(seq_along(z),h)),paste0,"",collapse="")
    .dna(stats::setNames(values,id))
}

#' Retrieve annotated CDS, reference FASTA or GenBank text
#'
#' @details Requires network access to NCBI. Record versions and annotations can
#'   change. Check the translation table and completeness before analysis.
#' @param accession One or more NCBI nucleotide accessions. Supply only one input
#'   source.
#' @param format NCBI return format for annotated CDS, record metadata or reference
#'   FASTA.
#' @param metadata Request parsed GenBank data or additional FASTA retrieval
#'   information.
#' @return A named list of records. With metadata, GenBank yields a cubit_records
#'   object and FASTA yields records, headers and retrieval metadata.
#' @seealso \code{\link{readFASTA}}, \code{\link{readGenBank}},
#'   \code{\link{get_seq}}, \code{\link{get_taxinfo}}
#' @family sequence input tools
#' @export
#' @examples
#' \dontrun{
#' fetchNCBI("NC_012920.1")
#' }
fetchNCBI <- function(accession, format=c("fasta_cds_na","gb","fasta"),metadata=FALSE) {
    format <- match.arg(format)
    if (!length(accession) || anyNA(accession) ||
        !all(grepl("^[a-zA-Z0-9_]+(\\.[0-9]+)?$",accession)))
        stop("Supply nucleotide accessions, not search expressions.")
    out <- lapply(accession,function(id) {
        Sys.sleep(0.4)
        url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?",
                      "db=nuccore&id=",id,"&rettype=",format,"&retmode=text&tool=cubit")
        z <- readLines(url, warn=FALSE)
        if (!length(z) || !startsWith(z[1],if(format=="gb") "LOCUS" else ">"))
            stop("No matching ",format," record for ",id)
        if (format=="gb") return(z)
        con <- textConnection(z)
        on.exit(close(con))
        readFASTA(con)
    })
    names(out) <- accession
    if(!metadata) return(out)
    attr(out,"retrieved_utc") <- format(Sys.time(),tz="UTC",usetz=TRUE)
    if(format=="gb") return(readGenBank(records=out))
    list(records=out,metadata=data.frame(accession=accession,format=format,
        retrieved_utc=attr(out,"retrieved_utc")),headers=lapply(out,names))
}

#' Retrieve accession, organism, sequence length and reference metadata
#'
#' @details Requires network access to NCBI. Record versions and annotations can
#'   change. Check the translation table and completeness before analysis.
#' @param genbank_ids NCBI nucleotide accessions.
#' @return A data frame of accession metadata.
#' @seealso \code{\link{readFASTA}}, \code{\link{readGenBank}},
#'   \code{\link{fetchNCBI}}, \code{\link{get_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' \dontrun{
#' get_taxinfo("NC_012920.1")
#' }
get_taxinfo <- function(genbank_ids) {
    records <- fetchNCBI(genbank_ids,"gb")
    do.call(rbind,lapply(names(records),function(id) {
        z <- records[[id]]
        field <- function(key) trimws(sub(key,"",grep(key,z,value=TRUE)[1]))
        data.frame(Accession=id,Version=sub(" .*","",field("^VERSION +")),
                   Species=field("^ +ORGANISM +"),Length=as.numeric(strsplit(field("^LOCUS +")," +")[[1]][2]),
                   PubMed=paste(trimws(sub("^ +PUBMED +","",grep("^ +PUBMED +",z,value=TRUE))),collapse=","))
    }))
}

#' Retrieve coding sequences for one nucleotide accession
#'
#' @details Requires network access to NCBI. Record versions and annotations can
#'   change. Check the translation table and completeness before analysis.
#' @param genbank_id One NCBI nucleotide accession.
#' @return A named vector of coding sequences.
#' @seealso \code{\link{readFASTA}}, \code{\link{readGenBank}},
#'   \code{\link{fetchNCBI}}, \code{\link{get_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' \dontrun{
#' gene_seq("NC_012920.1")
#' }
gene_seq <- function(genbank_id) {
    if(length(genbank_id)!=1) stop("Use get_seq for multiple records.")
    get_seq(genbank_id)[[1]]
}
#' Retrieve annotated coding sequences for multiple records
#'
#' @details Requires network access to NCBI. Record versions and annotations can
#'   change. Check the translation table and completeness before analysis. Requiring
#'   13 records checks the count only. Grouping requires unique gene tags.
#' @param genbank_ids NCBI nucleotide accessions.
#' @param all_pcgs NULL returns CDS by accession. TRUE keeps records with exactly 13
#'   CDS and groups by gene. FALSE groups all records by gene. Missing genes yield
#'   NA.
#' @return A list keyed by accession or, with explicit all_pcgs, by gene.
#' @seealso \code{\link{readFASTA}}, \code{\link{readGenBank}},
#'   \code{\link{fetchNCBI}}, \code{\link{get_taxinfo}}
#' @family sequence input tools
#' @export
#' @examples
#' \dontrun{
#' get_seq("NC_012920.1")
#' }
get_seq <- function(genbank_ids, all_pcgs=NULL) {
    if(!is.null(all_pcgs) && (!is.logical(all_pcgs) || length(all_pcgs)!=1 || is.na(all_pcgs)))
        stop("all_pcgs must be NULL, TRUE or FALSE.")
    records <- fetchNCBI(genbank_ids,"fasta_cds_na")
    if(is.null(all_pcgs)) return(records)
    .by_gene(records,all_pcgs)
}

#' Group annotated records by gene symbol
#' @noRd
.by_gene <- function(records,all_pcgs) {
    if(all_pcgs) records <- records[lengths(records)==13L]
    if(!length(records)) stop("No records contain exactly 13 CDS features.")
    records <- lapply(records,function(x) {
        ids <- names(x)
        genes <- sub(".*[[]gene=([^]]+)[]].*", "\\1", ids)
        if(any(ids==genes) || anyDuplicated(genes) || any(!nzchar(genes)))
            stop("Grouping requires a unique gene tag per CDS. Use all_pcgs=NULL for raw records.")
        stats::setNames(x,genes)
    })
    genes <- unique(unlist(lapply(records,names)))
    stats::setNames(lapply(genes,function(g)
        vapply(records,function(x) unname(x[g]),"")),genes)
}
#' Retrieve accession-level coding sequences without deduplication
#'
#' @details Requires network access to NCBI. Record versions and annotations can
#'   change. Check the translation table and completeness before analysis.
#' @param genbank_ids NCBI nucleotide accessions.
#' @return A list of annotated coding sequences keyed by accession.
#' @seealso \code{\link{readFASTA}}, \code{\link{readGenBank}},
#'   \code{\link{fetchNCBI}}, \code{\link{get_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' \dontrun{
#' species_seq("NC_012920.1")
#' }
species_seq <- function(genbank_ids) get_seq(genbank_ids)

#' Inspect terminal triplets in annotated coding records
#'
#' @details Requires network access to NCBI. Record versions and annotations can
#'   change. Check the translation table and completeness before analysis.
#' @param genbank_id One NCBI nucleotide accession.
#' @return A data frame with CDS identifiers, terminal triplets and triplet
#'   completeness.
#' @seealso \code{\link{readFASTA}}, \code{\link{readGenBank}},
#'   \code{\link{fetchNCBI}}, \code{\link{get_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' \dontrun{
#' gene_codon("NC_012920.1")
#' }
gene_codon <- function(genbank_id) {
    x <- gene_seq(genbank_id)
    data.frame(id=names(x),Start=substr(x,1,3),End=substring(x,pmax(1,nchar(x)-2)),
               complete_triplets=nchar(x)%%3==0)
}
#' Tabulate first and last triplets across accessions
#'
#' @details Requires network access to NCBI. Record versions and annotations can
#'   change. Check the translation table and completeness before analysis.
#' @param genbank_ids NCBI nucleotide accessions.
#' @return A data frame with accession, CDS identifier, terminal triplets and
#'   completeness.
#' @seealso \code{\link{readFASTA}}, \code{\link{readGenBank}},
#'   \code{\link{fetchNCBI}}, \code{\link{get_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' \dontrun{
#' cds_codon("NC_012920.1")
#' }
cds_codon <- function(genbank_ids) {
    do.call(rbind,lapply(genbank_ids,function(id) data.frame(Accession=id,gene_codon(id))))
}

#' Return reverse complements of DNA strings
#'
#' @param codon DNA string or strings.
#' @return A named vector of reverse-complemented sequences.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_taxinfo}}, \code{\link{gene_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' reversecomplement(c(a = "AGTCC", b = "TGCN"))
reversecomplement <- function(codon) {
    vapply(.dna(codon),function(x){
        if (grepl("[^ACGTRYSWKMBDHVN]",x)) stop("Invalid DNA.")
        paste(rev(strsplit(chartr("ACGTRYSWKMBDHVN","TGCAYRSWMKVHDBN",x),"")[[1]]),collapse="")
    },"",USE.NAMES=FALSE)
}

#' Return a built-in, Biostrings or custom translation map
#'
#' @details Tables 1, 2 and 11 are built in. Other supported IDs come from
#'   Biostrings. A custom map assigns each of the 64 DNA triplets a single
#'   uppercase amino acid symbol or * for stop. Context-dependent decoding and
#'   initiation-specific recoding are outside the model.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return Named character vector of 64 one-letter assignments with * for stops.
#' @seealso \code{\link{sequenceQC}}, \code{\link{validateCDS}},
#'   \code{\link{prepareCDS}}, \code{\link{detectGeneticCode}}
#' @family sequence input tools
#' @export
#' @examples
#' geneticCode(2)[c("TGA", "AGA", "AGG", "ATA")]
geneticCode <- function(code=1L) {
    b <- c("T","C","A","G")
    triplets <- paste0(rep(b,each=16),rep(rep(b,each=4),4),rep(b,16))
    aa <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG","")[[1]]
    names(aa) <- triplets
    if(length(code)==64L) {
        if(!is.character(code) || !setequal(names(code),triplets) ||
           anyNA(code) || !all(grepl("^[ACDEFGHIKLMNPQRSTVWYOU*]$",code)) ||
           !any(code!="*")) stop("Expected all 64 DNA codons named once with valid amino acid symbols.")
        return(stats::setNames(as.character(code[triplets]),triplets))
    }
    if(length(code)!=1L || is.na(code) || !grepl("^[1-9][0-9]*$",code))
        stop("Supply a translation table ID or a named 64-codon map.")
    if(!code %in% c(1,2,11)) {
        if(!requireNamespace("Biostrings",quietly=TRUE))
            stop("Install Biostrings for additional translation tables.")
        if(!as.character(code) %in% Biostrings::GENETIC_CODE_TABLE$id)
            stop("Unknown or unsupported translation table.")
        return(geneticCode(Biostrings::getGeneticCode(as.character(code))))
    }
    if(code==2) aa[c("TGA","ATA","AGA","AGG")] <- c("W","M","*","*")
    aa
}

#' Split an in-frame sequence into triplets
#'
#' @param sequence One DNA sequence in coding orientation.
#' @return A character vector of consecutive triplets.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_taxinfo}}, \code{\link{gene_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' extract_codons("ATGGCTTAA")
extract_codons <- function(sequence) {
    if (length(sequence)!=1 || !nzchar(sequence) || nchar(sequence)%%3!=0)
        stop("Expected one complete, in-frame sequence.")
    i <- seq.int(1,nchar(sequence),3)
    substring(sequence,i,i+2)
}

#' Check bases, triplet completeness and internal stops
#'
#' @details A complete terminal stop is allowed. The chosen table determines
#'   internal stops. Inspect failures before exclusions.
#' @param x Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return A data frame with one status per input sequence and its length in bases.
#' @seealso \code{\link{sequenceQC}}, \code{\link{prepareCDS}},
#'   \code{\link{detectGeneticCode}}, \code{\link{compareAnnotations}}
#' @family sequence input tools
#' @export
#' @examples
#' validateCDS(c(ok = "ATGGCTTAA", short = "ATGG", ambiguous = "ATGNNT"))
validateCDS <- function(x,code=1L) {
    x <- .dna(x)
    aa <- geneticCode(code)
    issues <- vapply(x,function(s) {
        if(!nzchar(s)) return("empty")
        if(grepl("[^ACGT]",s)) return("ambiguous or invalid bases")
        if(nchar(s)%%3) return("incomplete triplet")
        a <- aa[extract_codons(s)]
        if(any(a[-length(a)]=="*")) return("internal stop")
        if(all(a=="*")) return("no sense codons")
        "ok"
    },"")
    data.frame(id=names(x),bp=nchar(x),status=issues,row.names=NULL)
}
#' Count sense codons by sequence and translation table
#'
#' @details Check input with validateCDS() first. Stop codons are excluded from the
#'   columns.
#' @param x Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @param code Translation table ID or named 64-codon map as in geneticCode().
#' @return A sample-by-sense-codon matrix of counts including zeros.
#' @seealso \code{\link{get_rscu}}, \code{\link{rusc_seq}},
#'   \code{\link{codonPreference}}, \code{\link{codonEntropy}}
#' @family sequence input tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' codonCounts(dna)[, c("GCT", "GCC", "GCG")]
codonCounts <- function(x,code=1L) {
    x <- .dna(x)
    q <- validateCDS(x,code)
    if(any(q$status!="ok")) stop("Invalid CDS: ",paste(q$id[q$status!="ok"],collapse=", "),". Inspect validateCDS().")
    aa <- geneticCode(code)
    counts <- t(vapply(x,function(s)tabulate(match(extract_codons(s),names(aa)),64),integer(64)))
    colnames(counts) <- names(aa)
    counts[,aa!="*",drop=FALSE]
}

#' Reorganize named gene records by matched sample
#'
#' @param gene_seq Named list of genes with matched sample identifiers.
#' @return A list keyed by sample, containing vectors in gene order.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_taxinfo}}, \code{\link{gene_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' genes <- list(ND1 = c(a = "ATG", b = "GCC"), CYTB = c(b = "TTT", a = "GCT"))
#' gn2spec_seq(genes)
gn2spec_seq <- function(gene_seq) {
    if(!length(gene_seq)||is.null(names(gene_seq))||anyDuplicated(names(gene_seq)))
        stop("Expected a named list of genes.")
    ids <- names(gene_seq[[1]])
    if(!length(ids)||!all(vapply(gene_seq,function(g)
       !anyDuplicated(names(g)) && setequal(names(g),ids),logical(1))))
        stop("All genes require the same unique sample names.")
    stats::setNames(lapply(ids,function(id)vapply(gene_seq,function(g)g[[id]],"")),ids)
}
#' Concatenate genes by matching sample identifiers
#'
#' @details The same unique sample identifiers must occur in every gene. List order
#'   determines concatenation order.
#' @param seqs Named list of genes, each a sequence vector named by sample.
#' @return Named character vector with one concatenation per sample.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_taxinfo}}, \code{\link{gene_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' genes <- list(ND1 = c(a = "ATG", b = "GCC"), CYTB = c(b = "TTT", a = "GCT"))
#' add_seqs(genes)
add_seqs <- function(seqs) vapply(gn2spec_seq(seqs),paste0,"",collapse="")
#' Require complete triplets without trimming bases
#'
#' @param sequence Character vector of in-frame coding sequences in coding
#'   orientation. Unique names identify samples.
#' @return The input strings if all lengths are divisible by three. Otherwise an
#'   error.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_taxinfo}}, \code{\link{gene_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' filter_codon(c("ATGGCT", "ATG"))
filter_codon <- function(sequence) {
    if(any(nchar(sequence)%%3!=0)) stop("Incomplete codon. Inspect the annotation.")
    sequence
}
#' Check triplet lengths within each sequence group
#'
#' @param seqs List of coding sequence vectors, one vector per group.
#' @return A list of validated sequences in input group order.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_taxinfo}}, \code{\link{gene_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' codon_seq(list(group1 = dna, group2 = rev(dna)))
codon_seq <- function(seqs) lapply(seqs,filter_codon)
#' Keep the longest record for each parsed sample label
#'
#' @param seqs Named sequences. Text beginning with a space and opening parenthesis
#'   is removed for grouping.
#' @return Named sequences with the first longest sequence per parsed label.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_taxinfo}}, \code{\link{gene_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' unique_seq(c("A (1)" = "ATG", "A (2)" = "ATGGCT"))
unique_seq <- function(seqs) {
    id <- sub(" +[(].*$","",names(seqs))
    seqs[vapply(split(seq_along(id),id),function(j)j[which.max(nchar(seqs[j]))],integer(1))]
}
#' Extract unique two-part species names
#'
#' @param species_vector Vector of taxon names.
#' @return A vector of distinct names using at most two words per entry.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}},
#'   \code{\link{get_taxinfo}}, \code{\link{gene_seq}}
#' @family sequence input tools
#' @export
#' @examples
#' unique_species(c("Homo sapiens A", "Homo sapiens B"))
unique_species <- function(species_vector) {
    unique(vapply(strsplit(trimws(species_vector)," +"),function(z)paste(utils::head(z,2),collapse=" "),""))
}


#' Test a scalar table identifier without interpreting a custom map as an ID
#' @noRd
.table_id <- function(x,ids) length(x)==1L && x %in% ids

#' Compare IDs strictly and custom maps by their assignments
#' @noRd
.different_code <- function(x,y) {
    if(length(x)==1L && length(y)==1L) return(as.character(x)!=as.character(y))
    !identical(geneticCode(x),geneticCode(y))
}

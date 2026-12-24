# A record retains original qualifiers, coordinates and coding-oriented strings.
#' Parse one nucleotide GenBank record
#' @noRd
.read_record <- function(z,source) {
    value <- function(p) trimws(sub(p,"",grep(p,z,value=TRUE)[1]))
    ver <- sub(" .*","",value("^VERSION +"))
    start <- grep("^ORIGIN",z)
    if(sum(startsWith(z,"LOCUS"))!=1 || length(start)!=1 || is.na(ver) ||
       !any(z=="//")) stop("Expected one complete nucleotide GenBank record.")
    dna <- toupper(gsub("[^A-Za-z]","",paste(z[(start+1):(which(z=="//")[1]-1)],collapse="")))
    if(nchar(dna)!=as.numeric(strsplit(z[1]," +")[[1]][3])) stop("Record length mismatch.")
    pos <- grep("^     [^ ]",z)
    key <- trimws(substr(z[pos],1,20))
    parts <- lapply(which(key=="CDS"),function(i){
        b <- z[pos[i]:(c(pos,start)[i+1]-1)]
        field <- function(k) {
            a <- grep(paste0("^ +/",k,"="),b,value=TRUE)
            if(length(a)) paste(gsub('"',"",sub("^ +/[^=]+=","",a)),collapse=";") else ""
        }
        loc <- trimws(substring(b[1],22))
        if(!grepl("^(complement[(][<>]?[0-9]+[.][.][<>]?[0-9]+[)]|[<>]?[0-9]+[.][.][<>]?[0-9]+)$",loc))
            stop("Unsupported compound or uncertain CDS location in ",ver,": ",loc)
        j <- as.numeric(regmatches(loc,gregexpr("[0-9]+",loc))[[1]])
        if(j[1]<1 || j[1]>j[2] || j[2]>nchar(dna)) stop("Invalid CDS coordinates.")
        strand <- if(startsWith(loc,"complement")) "-" else "+"
        seq <- substr(dna,j[1],j[2])
        if(strand=="-") seq <- reversecomplement(seq)
        data.frame(version=ver,symbol=field("gene"),product=field("product"),
            synonym=field("gene_synonym"),location=loc,start=j[1],end=j[2],strand=strand,
            transl_table=field("transl_table"),codon_start=field("codon_start"),
            transl_except=field("transl_except"),sequence=seq)
    })
    if(!length(parts)) stop("No CDS in ",ver)
    d <- do.call(rbind,parts)
    tag <- function(k,v) ifelse(nzchar(v),paste0(" [",k,"=",v,"]"),"")
    h <- paste0(ver,"_",seq_len(nrow(d)),tag("gene",d$symbol),tag("product",d$product),
        tag("gene_synonym",d$synonym),tag("location",d$location),tag("transl_table",d$transl_table),
        tag("codon_start",d$codon_start),tag("transl_except",d$transl_except))
    list(cds=stats::setNames(d$sequence,h),annotations=d,genome=dna,
         metadata=data.frame(version=ver,organism=value("^ +ORGANISM +"),bp=nchar(dna),source=source))
}

#' Import simple GenBank CDS features and their source metadata
#'
#' @details Supply one full nucleotide record per file. Simple contiguous intervals
#'   and complements are supported. Compound locations are rejected.
#' @param file One or more paths to nucleotide GenBank flat files. Supply either
#'   file or records.
#' @param records List of GenBank records, each a vector of lines.
#' @return A cubit_records list containing cds, metadata, annotations and genomes.
#' @seealso \code{\link{readFASTA}}, \code{\link{fetchNCBI}}, \code{\link{get_seq}},
#'   \code{\link{get_taxinfo}}
#' @family record validation tools
#' @export
#' @examples
#' record <- c("LOCUS       SAMPLE 9 bp DNA", "VERSION     SAMPLE.1",
#'             "     CDS             1..9", '                     /gene="ND1"',
#'             "                     /transl_table=2", "ORIGIN", "        1 atggcctaa", "//")
#' readGenBank(records = list(record))$metadata
readGenBank <- function(file=NULL,records=NULL) {
    if(is.null(file)==is.null(records)) stop("Provide files or fetched GenBank records.")
    if(!is.null(file)) records <- lapply(file,readLines,warn=FALSE)
    if(!is.list(records) || !length(records)) stop("Expected a nonempty list of records.")
    rec <- lapply(records,.read_record,source=if(is.null(file)) "GenBank" else "file")
    meta <- do.call(rbind,lapply(rec,"[[","metadata"))
    if(anyDuplicated(meta$version)) stop("Duplicate accession versions.")
    ids <- if(!is.null(file) || is.null(names(records))) meta$version else names(records)
    if(anyNA(ids)||anyDuplicated(ids)||any(!nzchar(ids))) stop("Invalid record identifiers.")
    meta$id <- ids
    meta$retrieved_utc <- attr(records,"retrieved_utc",exact=TRUE)
    names(rec) <- ids
    structure(list(cds=lapply(rec,"[[","cds"),metadata=meta,
       annotations=do.call(rbind,lapply(rec,"[[","annotations")),
       genomes=vapply(rec,"[[","","genome")),class="cubit_records")
}

#' Check translation tables across annotated coding sequences
#'
#' @param x A readGenBank result, annotated CDS vector or headers with transl_table
#'   tags.
#' @return A single supported translation table number. Missing or mixed tables
#'   raise an error.
#' @seealso \code{\link{sequenceQC}}, \code{\link{validateCDS}},
#'   \code{\link{prepareCDS}}, \code{\link{compareAnnotations}}
#' @family record validation tools
#' @export
#' @examples
#' record <- c("LOCUS       SAMPLE 9 bp DNA", "VERSION     SAMPLE.1",
#'             "     CDS             1..9", '                     /gene="ND1"',
#'             "                     /transl_table=2", "ORIGIN", "        1 atggcctaa", "//")
#' d <- readGenBank(records = list(record))
#' detectGeneticCode(d)
detectGeneticCode <- function(x) {
    if(inherits(x,"cubit_records")) {
        a <- x$annotations$transl_table
    } else {
        if(is.list(x)) x <- unlist(x,use.names=TRUE)
        h <- if(!is.null(names(x))) names(x) else x
        a <- .tag(h,"transl_table")
    }
    if(!length(a) || anyNA(a) || any(a=="")) stop("Missing transl_table. Specify code explicitly.")
    if(length(unique(a))!=1) stop("Mixed translation tables. Analyze each code separately.")
    code <- as.integer(a[1])
    geneticCode(code)
    code
}

#' Compare CDS boundaries for two identical genomes
#'
#' @details Both records must have identical genomic DNA and unambiguous gene
#'   assignments. The difference is the second length minus the first.
#' @param x First single-record readGenBank result.
#' @param y Second single-record readGenBank result.
#' @return A table of gene names, versions, coordinates, lengths, change status and
#'   length differences.
#' @seealso \code{\link{sequenceQC}}, \code{\link{validateCDS}},
#'   \code{\link{prepareCDS}}, \code{\link{detectGeneticCode}}
#' @family record validation tools
#' @export
#' @examples
#' record <- c("LOCUS       SAMPLE 9 bp DNA", "VERSION     SAMPLE.1",
#'             "     CDS             1..9", '                     /gene="ND1"',
#'             "                     /transl_table=2", "ORIGIN", "        1 atggcctaa", "//")
#' d <- readGenBank(records = list(record))
#' other <- readGenBank(records = list(sub("1..9", "1..6", record, fixed = TRUE)))
#' compareAnnotations(d, other)
compareAnnotations <- function(x,y) {
    if(!inherits(x,"cubit_records") || !inherits(y,"cubit_records") ||
       length(x$cds)!=1 || length(y$cds)!=1) stop("Supply two single-record imports.")
    if(!identical(unname(x$genomes),unname(y$genomes))) stop("Coordinate comparison requires identical genomes.")
    select <- function(z) {
        a <- z$annotations
        m <- matchGene(a$symbol,a$product,a$synonym)
        if(any(m$gene=="") || anyDuplicated(m$gene)) stop("Resolve duplicate or conflicting gene labels.")
        data.frame(gene=m$gene,version=a$version,location=a$location,bp=nchar(a$sequence))
    }
    out <- merge(select(x),select(y),by="gene",all=TRUE)
    out$status <- with(out,ifelse(is.na(location.x),"added",ifelse(is.na(location.y),"missing",
        ifelse(location.x==location.y,"same","changed"))))
    out$delta_bp <- out$bp.y-out$bp.x
    out
}

#' Inspect reading frames, ambiguous bases and exclusions
#'
#' @details A complete terminal stop is allowed. The chosen table determines
#'   internal stops. Inspect failures before exclusions.
#' @param x A coding sequence vector or cubit result. A result returns its stored
#'   quality table.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid).
#' @return A data frame with one status per input sequence and its length in bases.
#' @seealso \code{\link{validateCDS}}, \code{\link{prepareCDS}},
#'   \code{\link{detectGeneticCode}}, \code{\link{compareAnnotations}}
#' @family record validation tools
#' @export
#' @examples
#' sequenceQC(c(ok = "ATGGCTTAA", short = "ATGG", ambiguous = "ATGNNT"))
sequenceQC <- function(x,code=1L) {
    if(is.list(x) && !is.null(x$quality)) return(x$quality)
    x <- .dna(x)
    q <- validateCDS(x,code)
    q$remainder <- nchar(x)%%3
    q$ambiguous <- nchar(gsub("[ACGT]","",x))
    q$included <- q$status=="ok"
    q
}

#' Audit terminal stops, remainder trimming and ambiguous codons
#'
#' @details Strict mode preserves unresolved incomplete triplets as failures.
#'   Trimming assumes the start frame is correct. Omitting codons changes adjacency
#'   and can distort dinucleotide statistics.
#' @param x Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid).
#' @param allow_partial Allow records explicitly marked partial if they pass frame
#'   and sequence checks.
#' @param incomplete Use strict validation or trim trailing bases explicitly.
#' @param ambiguous Use "exclude" or "omit_codon" for triplets containing ambiguous
#'   bases.
#' @return A list of retained sequences, a quality log containing raw and final
#'   statuses, and the code.
#' @seealso \code{\link{sequenceQC}}, \code{\link{validateCDS}},
#'   \code{\link{detectGeneticCode}}, \code{\link{compareAnnotations}}
#' @family record validation tools
#' @export
#' @examples
#' prepareCDS(c(a = "ATGGCCT", b = "ATGNNNGCC"), incomplete = "trim",
#'            ambiguous = "omit_codon")
prepareCDS <- function(x,code=1L,allow_partial=FALSE,incomplete="strict",ambiguous="exclude") {
    x <- .dna(x)
    incomplete <- match.arg(incomplete,c("strict","trim"))
    ambiguous <- match.arg(ambiguous,c("exclude","omit_codon"))
    q <- sequenceQC(x,code)
    q$raw_status <- q$status
    q$omitted_codons <- 0L
    q$trimmed <- 0L
    q$removed_stop <- NA_character_
    out <- x
    for(i in seq_along(x)) {
        s <- x[i]
        if(incomplete=="trim" && nchar(s)%%3) {
            q$trimmed[i] <- nchar(s)%%3
            s <- substr(s,1,nchar(s)-q$trimmed[i])
        }
        if(ambiguous=="omit_codon" && nchar(s)>0 && nchar(s)%%3==0) {
            a <- extract_codons(s)
            bad <- grepl("[^ACGT]",a)
            q$omitted_codons[i] <- sum(bad)
            s <- paste(a[!bad],collapse="")
        }
        v <- validateGene(s,names(x)[i],code,allow_partial)
        q$status[i] <- v$status
        q$removed_stop[i] <- v$removed_stop
        out[i] <- v$sequence
    }
    q$included <- q$status=="ok"
    q$retained_bp <- nchar(out)
    list(sequences=out[q$included],quality=q,code=code)
}

#' Check translation table consistency
#' @noRd
.check_table <- function(x,code) {
    table <- x$annotations$transl_table
    if(any(nzchar(table) & table!=code,na.rm=TRUE))
        stop("Translation table conflicts with the requested code.")
}

# First complete ATG-initiated region on the supplied strand.
#' Find the first complete ATG-to-stop region on the given strand
#'
#' @param dna_sequence One forward DNA string. Only ATG starts are searched.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid).
#' @return A coding string including its stop, or NULL if no complete region is
#'   found.
#' @seealso \code{\link{sim_dna}}, \code{\link{generate_random_dna}},
#'   \code{\link{fill_emtdf}}, \code{\link{reshape_codon}}
#' @family sequence utilities
#' @export
#' @examples
#' extract_codon_region("CATGCTAACCTAA")
extract_codon_region <- function(dna_sequence, code=1L) {
    s <- .dna(as.character(dna_sequence))
    if(length(s)!=1L || grepl("[^ACGT]",s)) stop("Supply one unambiguous DNA string.")
    aa <- geneticCode(code)
    starts <- gregexpr("ATG",s,fixed=TRUE)[[1]]
    if(starts[1]<0) return(NULL)
    # Later starts in an already scanned frame share its remaining stops.
    for(i in starts[!duplicated(starts %% 3L)]) {
        if(i+5L>nchar(s)) next
        pos <- seq.int(i+3L,nchar(s)-2L,3L)
        j <- which(aa[substring(s,pos,pos+2L)]=="*")[1]
        if(!is.na(j)) return(unname(substr(s,i,pos[j]+2L)))
    }
    NULL
}

#' Check synthetic sequence lengths
#' @noRd
.valid_length <- function(n) {
    if(!is.numeric(n) || length(n)!=1L || !is.finite(n) || n<0 ||
       n!=floor(n) || n>.Machine$integer.max) stop("Expected a nonnegative integer length.")
    as.integer(n)
}
#' Sample an exact number of equally probable DNA bases
#'
#' @param length Number of independent uniform DNA bases to sample.
#' @return One synthetic DNA string.
#' @seealso \code{\link{extract_codon_region}}, \code{\link{generate_random_dna}},
#'   \code{\link{fill_emtdf}}, \code{\link{reshape_codon}}
#' @family sequence utilities
#' @export
#' @examples
#' set.seed(42)
#' sim_dna(12)
sim_dna <- function(length) {
    paste0(sample(c("A","T","G","C"),.valid_length(length),replace=TRUE),collapse="")
}
#' Draw a random DNA string in an inclusive length range
#'
#' @param min_len Minimum length inclusive.
#' @param max_len Maximum length inclusive.
#' @return One synthetic DNA string.
#' @seealso \code{\link{extract_codon_region}}, \code{\link{sim_dna}},
#'   \code{\link{fill_emtdf}}, \code{\link{reshape_codon}}
#' @family sequence utilities
#' @export
#' @examples
#' set.seed(42)
#' generate_random_dna(10, 15)
generate_random_dna <- function(min_len=40, max_len=50) {
    a <- .valid_length(min_len)
    b <- .valid_length(max_len)
    if(a>b) stop("min_len exceeds max_len.")
    sim_dna(a + (sample.int(as.double(b)-a+1,1)-1))
}

#' Normalize gene order tables
#' @noRd
.gene_table <- function(df) {
    if(!is.data.frame(df)) stop("Expected a data frame.")
    if(!"Gene" %in% names(df) && "id" %in% names(df)) df$Gene <- df$id
    if(!"Gene" %in% names(df)) stop("Missing Gene or id column.")
    df$Gene <- as.character(df$Gene)
    df
}
#' Fill missing gene labels using a matching reference table
#'
#' @param df Empty data frame or gene table with Gene, Start and End columns.
#' @param reference_df Reference data frame with a Gene column in matching row
#'   order.
#' @return Data frame aligned to reference gene labels.
#' @seealso \code{\link{extract_codon_region}}, \code{\link{sim_dna}},
#'   \code{\link{generate_random_dna}}, \code{\link{reshape_codon}}
#' @family sequence utilities
#' @export
#' @examples
#' d <- data.frame(Gene = c("A", "B"), Start = c("ATG", "ATA"), End = c("TAG", "TAA"))
#' fill_emtdf(data.frame(), d)
fill_emtdf <- function(df, reference_df) {
    ref <- .gene_table(reference_df)
    if(!is.data.frame(df)) stop("Expected a data frame.")
    if(!nrow(df)) {
        df <- ref
        for(n in setdiff(names(df),"Gene")) df[[n]][] <- NA
    }
    df <- .gene_table(df)
    absent <- is.na(df$Gene) | !nzchar(trimws(df$Gene))
    if(any(absent)) {
        if(nrow(df)!=nrow(ref) || any(df$Gene[!absent]!=ref$Gene[!absent]))
            stop("Reference rows do not correspond to the input.")
        df$Gene[absent] <- ref$Gene[absent]
    }
    df
}
#' Reshape start and end triplets to one row per species
#'
#' @param df Data frame with Gene, Start and End columns.
#' @param name Species label for the output row.
#' @return One row per species with start and end columns for each gene.
#' @seealso \code{\link{extract_codon_region}}, \code{\link{sim_dna}},
#'   \code{\link{generate_random_dna}}, \code{\link{fill_emtdf}}
#' @family sequence utilities
#' @export
#' @examples
#' d <- data.frame(Gene = c("A", "B"), Start = c("ATG", "ATA"), End = c("TAG", "TAA"))
#' reshape_codon(d, "sample")
reshape_codon <- function(df, name) {
    df <- .gene_table(df)
    if(length(name)!=1 || is.na(name) || !nrow(df) || !all(c("Start","End") %in% names(df)) ||
       anyNA(df$Gene) || any(!nzchar(df$Gene)) || anyDuplicated(df$Gene))
        stop("Supply a species name, unique genes, Start and End.")
    out <- data.frame(Species=as.character(name))
    for(i in seq_len(nrow(df))) for(k in c("Start","End"))
        out[[paste(df$Gene[i],k,sep="_")]] <- as.character(df[[k]][i])
    out
}

#' Score changes to the two neighbours of each circular gene
#'
#' @details The first and last genes are neighbours on the circle. Direction
#'   matters.
#' @param benchmark Unique gene labels in circular order.
#' @param species List of gene orders, optionally named. Alternating headers and
#'   orders are also accepted.
#' @return A list containing result (scores by gene), count, rs (sample totals) and
#'   cnt.
#' @seealso \code{\link{extract_codon_region}}, \code{\link{sim_dna}},
#'   \code{\link{generate_random_dna}}, \code{\link{fill_emtdf}}
#' @family sequence utilities
#' @export
#' @examples
#' order1 <- c("A", "B", "C", "D")
#' getResult(order1, list(x = rev(order1)))
getResult <- function(benchmark, species) {
    b <- trimws(benchmark)
    if(length(b)<2 || anyNA(b) || any(!nzchar(b)) || anyDuplicated(b))
        stop("A circular benchmark needs unique, nonempty gene names.")
    if(!is.list(species) || !length(species)) stop("Supply a list of gene orders.")
    count <- rep(1,length(species))
    if(is.null(names(species)) && length(species)%%2==0 &&
       all(lengths(species)[seq(1,length(species),2)]==1)) {
        idx <- seq(2,length(species),2)
        ids <- trimws(sub("^>","",unlist(species[idx-1])))
        species <- species[idx]
        for(i in seq_along(species)) {
            z <- unlist(species[[i]])
            if(grepl("^[0-9]+$",z[1]) && !z[1] %in% b) {
                count[i] <- as.numeric(z[1])
                z <- z[-1]
            }
            species[[i]] <- z
        }
        names(species) <- ids
        count <- count[seq_along(species)]
    }
    if(is.null(names(species))) names(species) <- paste0("sample",seq_along(species))
    if(anyNA(names(species)) || any(!nzchar(names(species)))) stop("Empty sample ID.")
    flank <- function(x,i) x[(i-1L+c(-1L,1L)) %% length(x)+1L]
    result <- lapply(species,function(z) {
        z <- trimws(unlist(z))
        if(!length(z) || anyNA(z) || any(!nzchar(z))) stop("Invalid gene order.")
        scores <- vapply(seq_along(b),function(i) {
            hits <- which(z==b[i])
            if(!length(hits)) return(2)
            sum(vapply(hits,function(j) sum(flank(b,i)!=flank(z,j)),0))
        },0)
        as.list(stats::setNames(scores,b))
    })
    totals <- vapply(result,function(z) sum(unlist(z)),0)
    rs <- lapply(split(totals,names(result)),sum)
    list(result=result,count=count,rs=rs,cnt=sum(count))
}

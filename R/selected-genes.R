#' Resolve input sources into per-sample records
#' @noRd
.record_list <- function(x,file,accession,infer_missing) {
    if(sum(!vapply(list(x,file,accession),is.null,TRUE))!=1L)
        stop("Supply one of x, file or accession.")
    if(!is.null(accession)) {
        if(!infer_missing) return(get_seq(unname(accession)))
        return(stats::setNames(lapply(accession,function(id) {
            tryCatch(get_seq(id)[[1]],error=function(e) {
                if(startsWith(conditionMessage(e),"No matching fasta_cds_na record")) return(character())
                stop(e)
            })
        }),accession))
    }
    if(!is.null(file)) {
        x <- readFASTA(file)
        id <- .tag(names(x),"accession")
        if(all(is.na(id))) id <- rep("sample",length(x))
        if(anyNA(id)) stop("Supply an accession tag for every CDS.")
        return(split(x,factor(id,levels=unique(id))))
    }
    if(is.character(x)) x <- list(sample=x)
    if(!is.list(x)) stop("Supply a named list of named CDS vectors.")
    x
}

#' Select a matched panel of annotated coding sequences
#'
#' @details Check conflicts and missing genes before concatenation. Candidate
#'   recovery is opt-in. Only explicitly approved review candidates can enter the
#'   panel.
#' @param genes Gene names in the desired order. Use "all" for the 13 vertebrate
#'   mitochondrial protein-coding genes.
#' @param accession One or more NCBI nucleotide accessions. Supply only one input
#'   source.
#' @param x A named list of annotated CDS vectors by sample, a single CDS vector or
#'   a readGenBank result.
#' @param file Path to a FASTA file.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid).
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
#' @return A list with matched genes, valid_genes, retained samples, quality,
#'   coordinates, inferred candidates and coverage.
#' @seealso \code{\link{concatenateGenes}}, \code{\link{geneCoverage}},
#'   \code{\link{plotGeneCoverage}}, \code{\link{geneDictionary}}
#' @family gene panel tools
#' @export
#' @examples
#' samples <- list(a = c(COI = "ATGGCCTAA", cytb = "ATGAACTAA"),
#'                 b = c(COX1 = "ATGGCTTAG", CYTB = "ATGTTTTAG"))
#' extractGenes(c("COX1", "CYTB"), x = samples)$quality
extractGenes <- function(genes, accession=NULL, x=NULL, file=NULL, code=2L,
                         genome_type=if(code==2) "mitochondrial" else "other",
                         gene_matching="auto", allow_partial=FALSE, omit_first=FALSE,
                         infer_missing=FALSE, reference="auto", genomes=NULL,
                         min_identity=0.75, approved=NULL) {
    genome_type <- match.arg(genome_type,c("mitochondrial","other"))
    gene_matching <- match.arg(gene_matching,c("auto","exact"))
    if(identical(genes,"all")) {
        if(genome_type!="mitochondrial") stop("Specify gene names outside the mitochondrial panel.")
        genes <- c("ND1","ND2","COX1","COX2","ATP8","ATP6","COX3","ND3","ND4L","ND4","ND5","ND6","CYTB")
        if(!is.null(accession) && is.null(x)) {
            x <- fetchNCBI(accession,"gb",metadata=TRUE)
            accession <- NULL
        }
    }
    if(inherits(x,"cubit_records")) {
        .check_table(x,code)
        if(infer_missing && is.null(genomes)) genomes <- x$genomes
        x <- x$cds
    }
    requested <- unname(trimws(genes))
    genes <- if(gene_matching=="auto") normalizeGene(requested,genome_type) else requested
    check <- function(v) !length(v) || anyNA(v) || any(!nzchar(v)) || anyDuplicated(v)>0
    if(!is.null(accession) && check(accession)) stop("Use unique nonempty accession IDs.")
    if(check(genes)) stop("Supply unique gene identifiers after alias resolution.")
    if(infer_missing && (code!=2 || genome_type!="mitochondrial"))
        stop("Reference recovery is limited to vertebrate mitochondrial DNA (code 2).")
    if(!is.null(approved) && !infer_missing) stop("Approval requires infer_missing=TRUE.")
    if(!is.null(genomes) && check(names(genomes))) stop("Name reference genomes by target accession.")
    if(infer_missing && !is.null(file) && is.null(x) && is.null(accession) && is.null(genomes)) {
        fa <- readFASTA(file)
        if(!any(grepl("\\[(gene|protein|product|gene_synonym)=",names(fa))) && is.list(reference)) {
            genomes <- fa
            file <- NULL
        }
    }
    if(is.null(x) && is.null(file) && is.null(accession) && !is.null(genomes))
        x <- stats::setNames(rep(list(character()),length(genomes)),names(genomes))
    records <- .record_list(x,file,accession,infer_missing)
    ids <- names(records)
    if(check(ids)) stop("Each sample needs one unique identifier.")
    features <- lapply(records,.features,type=genome_type,mode=gene_matching)
    extra <- if(is.list(reference)) lapply(reference,.features,type=genome_type,mode=gene_matching) else list()
    if(length(extra) && (check(names(extra)) || any(names(extra) %in% ids)))
        stop("External reference IDs must be unique and distinct from targets.")
    pool <- c(features,extra)
    if(infer_missing && !is.list(reference) && !identical(reference,"auto") &&
       !all(reference %in% ids)) stop("Use donor sample IDs or a named list of external CDS records.")
    rows <- list()
    for(k in seq_along(genes)) {
        g <- genes[k]
        refs <- vapply(pool,function(d) {
            j <- which(d$gene==g)
            if(length(j)!=1L) return(NA_character_)
            validateGene(d$sequence[j],d$header[j],code)$sequence
        },"")
        for(id in ids) {
            d <- features[[id]]
            ix <- which(d$gene==g)
            flag <- if(!length(ix)) "missing" else if(length(ix)>1) "duplicate" else "ok"
            if(!is.null(d) && any(d$method=="conflict")) {
                bad <- d[d$method=="conflict",,drop=FALSE]
                involved <- c(normalizeGene(bad$symbol,genome_type),
                    normalizeGene(unlist(strsplit(bad$synonym,"[,;|]")),genome_type),
                    matchGene("",bad$product,genome_type=genome_type)$gene)
                if(g %in% involved) flag <- "conflict"
            }
            row <- data.frame(accession=id,requested=requested[k],gene=g,original=NA_character_,
                method="unmatched",status=flag,start=NA_real_,end=NA_real_,strand=NA_character_,
                location=NA_character_,raw_bp=NA_integer_,partial=NA,removed_stop=NA_character_,
                reference=NA_character_,identity=NA_real_,coverage=NA_real_,protein_identity=NA_real_,
                start_ok=NA,stop_confirmed=NA,synteny=NA_character_,sequence=NA_character_)
            if(flag=="ok") {
                row$original <- d$symbol[ix]
                row$method <- d$method[ix]
                for(n in c("start","end","strand","location")) row[[n]] <- d[[n]][ix]
                v <- validateGene(d$sequence[ix],d$header[ix],code,allow_partial,omit_first)
                for(n in names(v)) row[[n]] <- v[[n]]
            } else if(flag=="missing" && infer_missing) {
                donors <- refs[names(refs)!=id & !is.na(refs)]
                if(is.list(reference)) donors <- donors[names(donors) %in% names(extra)]
                donors <- selectReference(donors,if(is.list(reference)) "auto" else reference)
                row$status <- "no reference"
                if(length(donors)) {
                    if(!id %in% names(genomes) && !is.null(accession)) {
                        raw <- fetchNCBI(id,"fasta")[[1]]
                        if(length(raw)!=1) stop("Expected a single genome for ",id)
                        genomes[id] <- unname(raw)
                    }
                    row$status <- "no genome"
                    if(id %in% names(genomes)) {
                        candidate <- inferGene(genomes[[id]],donors,min_identity=min_identity)
                        row$status <- "no supported hit"
                        if(!is.null(candidate)) {
                            row$method <- "inferred"
                            for(n in intersect(names(row),names(candidate))) row[[n]] <- candidate[[n]]
                            row$raw_bp <- nchar(row$sequence)
                            donor <- pool[[row$reference]]
                            left <- .flanks(d,g,row$start)
                            right <- .flanks(donor,g,donor$start[donor$gene==g])
                            if(length(left) && length(right)) row$synteny <- if(identical(left,right)) "consistent" else "discordant"
                            if(row$status=="review" && identical(row$synteny,"discordant")) row$status <- "discordant neighbours"
                            if(omit_first) row$sequence <- substring(row$sequence,4)
                            if(row$status=="review" && paste(id,g,sep=":") %in% approved)
                                row$status <- "approved"
                        }
                    }
                }
            }
            rows[[length(rows)+1L]] <- row
        }
    }
    map <- do.call(rbind,rows)
    map$retained_bp <- nchar(map$sequence)
    keep <- ids[!ids %in% map$accession[!map$status %in% c("ok","approved")]]
    map$included <- map$accession %in% keep
    seqs <- stats::setNames(lapply(genes,function(g) {
        j <- map$gene==g & map$included
        stats::setNames(map$sequence[j],map$accession[j])
    }),genes)
    qc <- map[,names(map)!="sequence"]
    good <- map[map$status %in% c("ok","approved"),]
    valid <- stats::setNames(good$sequence,make.unique(paste(good$accession,good$gene,sep=":")))
    list(genes=seqs,valid_genes=valid,retained=keep,quality=qc,qc=qc,gene_mapping=qc,
         gene_coordinates=qc[,c("accession","gene","start","end","strand","location","method","status")],
         inferred_genes=map[map$method=="inferred",,drop=FALSE],
         gene_coverage=geneCoverage(qc))
}

#' Join checked coding bodies in requested order using sample IDs
#'
#' @details The same unique sample identifiers must occur in every gene. List order
#'   determines concatenation order.
#' @param genes Named list of genes, each a sequence vector named by sample.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid).
#' @return Named character vector with one concatenation per sample.
#' @seealso \code{\link{extractGenes}}, \code{\link{geneCoverage}},
#'   \code{\link{plotGeneCoverage}}, \code{\link{geneDictionary}}
#' @family gene panel tools
#' @export
#' @examples
#' genes <- list(ND1 = c(a = "ATG", b = "GCC"), CYTB = c(b = "TTT", a = "GCT"))
#' concatenateGenes(genes)
concatenateGenes <- function(genes, code=2L) {
    if(!is.list(genes) || !length(genes) || is.null(names(genes)) ||
        anyNA(names(genes)) || any(!nzchar(names(genes))) || anyDuplicated(names(genes)))
        stop("Use a named list of genes.")
    clean <- lapply(genes,function(v) {
        if(!length(v) || is.null(names(v))) stop("Each gene needs named samples.")
        vapply(v,function(s) {
            a <- validateGene(s,code=code)
            if(a$status!="ok") stop(a$status)
            a$sequence
        },"")
    })
    add_seqs(clean)
}

#' Tabulate the matching method or exclusion status for each gene
#'
#' @param x A gene selection result or its gene mapping table.
#' @return A sample-by-gene matrix of matching methods or exclusion statuses.
#' @seealso \code{\link{extractGenes}}, \code{\link{concatenateGenes}},
#'   \code{\link{plotGeneCoverage}}, \code{\link{geneDictionary}}
#' @family gene panel tools
#' @export
#' @examples
#' samples <- list(a = c(COI = "ATGGCCTAA", cytb = "ATGAACTAA"),
#'                 b = c(COX1 = "ATGGCTTAG", CYTB = "ATGTTTTAG"))
#' p <- extractGenes(c("COX1", "CYTB"), x = samples)
#' geneCoverage(p)
geneCoverage <- function(x) {
    d <- if(is.data.frame(x)) x else x$gene_mapping
    out <- matrix(NA_character_,length(unique(d$accession)),length(unique(d$gene)),
                  dimnames=list(unique(d$accession),unique(d$gene)))
    out[cbind(d$accession,d$gene)] <- ifelse(d$status=="ok",d$method,d$status)
    out
}

#' Plot gene identification and quality status by sample
#'
#' @param x A gene selection result or its gene mapping table. A coverage matrix is
#'   also accepted.
#' @return A sample-by-gene matrix of matching methods or exclusion statuses.
#'   Returned invisibly after plotting.
#' @seealso \code{\link{extractGenes}}, \code{\link{concatenateGenes}},
#'   \code{\link{geneCoverage}}, \code{\link{geneDictionary}}
#' @family gene panel tools
#' @export
#' @examples
#' samples <- list(a = c(COI = "ATGGCCTAA", cytb = "ATGAACTAA"),
#'                 b = c(COX1 = "ATGGCTTAG", CYTB = "ATGTTTTAG"))
#' p <- extractGenes(c("COX1", "CYTB"), x = samples)
#' plotGeneCoverage(p)
plotGeneCoverage <- function(x) {
    mat <- if(is.matrix(x)) x else geneCoverage(x)
    ok <- mat %in% c("exact","normalized","synonym","product","approved")
    colors <- matrix(ifelse(ok,"#C5EAE3",ifelse(mat=="review","#FFE5A7","#F8D4CA")),nrow(mat))
    nr <- nrow(mat)
    nc <- ncol(mat)
    par0 <- graphics::par(mar=c(3,8,3,1))
    on.exit(graphics::par(par0))
    graphics::plot.new()
    graphics::plot.window(c(0,nc),c(0,nr),xaxs="i",yaxs="i")
    for(j in seq_len(nc)) {
        y <- nr-seq_len(nr)
        graphics::rect(j-1,y,j,y+1,col=colors[,j],border="white")
        graphics::text(j-.5,y+.5,mat[,j],cex=min(.8,6/nc,20/nr))
    }
    graphics::axis(2,at=nr-seq_len(nr)+.5,labels=rownames(mat),tick=FALSE,las=1,cex.axis=.75)
    graphics::axis(3,at=seq_len(nc)-.5,labels=colnames(mat),tick=FALSE,cex.axis=.8)
    invisible(mat)
}

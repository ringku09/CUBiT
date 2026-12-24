# Coding sequences are already oriented and in frame. Never silently trim bases.
.dna <- function(x) {
    if (is.list(x)) x <- unlist(x)
    if (!is.character(x) || !length(x) || anyNA(x)) stop("Expected DNA strings.")
    x <- chartr("U","T",toupper(gsub("[[:space:]]","",x)))
    if (is.null(names(x))) names(x) <- paste0("seq",seq_along(x))
    if (anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))
        stop("Each sequence needs a unique identifier.")
    x
}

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

gene_seq <- function(genbank_id) {
    if(length(genbank_id)!=1) stop("Use get_seq for multiple records.")
    get_seq(genbank_id)[[1]]
}
get_seq <- function(genbank_ids, all_pcgs=NULL) {
    if(!is.null(all_pcgs) && (!is.logical(all_pcgs) || length(all_pcgs)!=1 || is.na(all_pcgs)))
        stop("all_pcgs must be NULL, TRUE or FALSE.")
    records <- fetchNCBI(genbank_ids,"fasta_cds_na")
    if(is.null(all_pcgs)) return(records)
    .by_gene(records,all_pcgs)
}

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
species_seq <- function(genbank_ids) get_seq(genbank_ids)

gene_codon <- function(genbank_id) {
    x <- gene_seq(genbank_id)
    data.frame(id=names(x),Start=substr(x,1,3),End=substring(x,pmax(1,nchar(x)-2)),
               complete_triplets=nchar(x)%%3==0)
}
cds_codon <- function(genbank_ids) {
    do.call(rbind,lapply(genbank_ids,function(id) data.frame(Accession=id,gene_codon(id))))
}

reversecomplement <- function(codon) {
    vapply(.dna(codon),function(x){
        if (grepl("[^ACGTRYSWKMBDHVN]",x)) stop("Invalid DNA.")
        paste(rev(strsplit(chartr("ACGTRYSWKMBDHVN","TGCAYRSWMKVHDBN",x),"")[[1]]),collapse="")
    },"",USE.NAMES=FALSE)
}

geneticCode <- function(code=1L) {
    if(length(code)!=1 || !code %in% c(1,2,11)) stop("Supported tables are 1, 2 and 11.")
    b <- c("T","C","A","G")
    triplets <- paste0(rep(b,each=16),rep(rep(b,each=4),4),rep(b,16))
    aa <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG","")[[1]]
    names(aa) <- triplets
    if(code==2) aa[c("TGA","ATA","AGA","AGG")] <- c("W","M","*","*")
    aa
}

extract_codons <- function(sequence) {
    if (length(sequence)!=1 || !nzchar(sequence) || nchar(sequence)%%3!=0)
        stop("Expected one complete, in-frame sequence.")
    i <- seq.int(1,nchar(sequence),3)
    substring(sequence,i,i+2)
}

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
codonCounts <- function(x,code=1L) {
    x <- .dna(x)
    q <- validateCDS(x,code)
    if(any(q$status!="ok")) stop("Invalid CDS: ",paste(q$id[q$status!="ok"],collapse=", "),". Inspect validateCDS().")
    aa <- geneticCode(code)
    counts <- t(vapply(x,function(s)tabulate(match(extract_codons(s),names(aa)),64),integer(64)))
    colnames(counts) <- names(aa)
    counts[,aa!="*",drop=FALSE]
}

gn2spec_seq <- function(gene_seq) {
    if(!length(gene_seq)||is.null(names(gene_seq))||anyDuplicated(names(gene_seq)))
        stop("Expected a named list of genes.")
    ids <- names(gene_seq[[1]])
    if(!length(ids)||!all(vapply(gene_seq,function(g)
       !anyDuplicated(names(g)) && setequal(names(g),ids),logical(1))))
        stop("All genes require the same unique sample names.")
    stats::setNames(lapply(ids,function(id)vapply(gene_seq,function(g)g[[id]],"")),ids)
}
add_seqs <- function(seqs) vapply(gn2spec_seq(seqs),paste0,"",collapse="")
filter_codon <- function(sequence) {
    if(any(nchar(sequence)%%3!=0)) stop("Incomplete codon. Inspect the annotation.")
    sequence
}
codon_seq <- function(seqs) lapply(seqs,filter_codon)
unique_seq <- function(seqs) {
    id <- sub(" +[(].*$","",names(seqs))
    seqs[vapply(split(seq_along(id),id),function(j)j[which.max(nchar(seqs[j]))],integer(1))]
}
unique_species <- function(species_vector) {
    unique(vapply(strsplit(trimws(species_vector)," +"),function(z)paste(utils::head(z,2),collapse=" "),""))
}

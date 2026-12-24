#' Collect named tables for CSV and HTML output
#' @noRd
.result_tables <- function(x) {
    if(!is.list(x) || is.null(x$quality) || is.null(x$code)) stop("Expected a cubit result.")
    label <- if(length(x$code)==1L) x$code else "custom"
    out <- list(settings=data.frame(code=label,version=as.character(utils::packageVersion("cubit"))),
                metadata=x$metadata,quality=x$quality,genes=x$gene_summary)
    if(label=="custom") out$translation <- data.frame(codon=names(x$code),amino_acid=unname(x$code))
    collect <- function(z) {
        tabs <- c(list(summary=z$summary,p2=z$p2,sensitivity=z$sensitivity),z$tests)
        for(k in c("counts","rscu","dinucleotide","amino_acids")) {
            m <- z[[k]]
            if(is.matrix(m)) tabs[[k]] <- data.frame(id=rownames(m),m,check.names=FALSE,row.names=NULL)
        }
        tabs
    }
    if(!is.null(x$summary)) out <- c(out,collect(x))
    if(!is.null(x$concatenated)) out <- c(out,collect(x$concatenated))
    for(i in seq_along(x$separate)) {
        a <- collect(x$separate[[i]])
        names(a) <- paste0("gene_",i,"_",names(a))
        out[[paste0("gene_",i,"_name")]] <- data.frame(gene=names(x$separate)[i])
        out <- c(out,a)
    }
    Filter(is.data.frame,out)
}

#' Write analysis and quality tables to CSV files
#'
#' @param x An analysis returned by cubit(), including its quality table.
#' @param directory Destination directory for CSV tables.
#' @param overwrite Permit replacement of existing output.
#' @return The CSV paths, invisibly.
#' @seealso \code{\link{cubit}}, \code{\link{CUBiT}}, \code{\link{cubitReport}}
#' @family reporting tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' folder <- tempfile()
#' exportCUB(cubit(dna), folder)
#' list.files(folder)
exportCUB <- function(x,directory="cubit-results",overwrite=FALSE) {
    a <- .result_tables(x)
    paths <- file.path(directory,paste0(names(a),".csv"))
    if(!overwrite && any(file.exists(paths))) stop("Output exists.")
    if(!dir.exists(directory) && !dir.create(directory,recursive=TRUE)) stop("Cannot create directory.")
    for(i in seq_along(a)) utils::write.csv(a[[i]],paths[i],row.names=FALSE)
    invisible(paths)
}

#' Create a self-contained HTML analysis report
#'
#' @param x An analysis returned by cubit(), including its quality table.
#' @param file Output path for the self-contained HTML report.
#' @param overwrite Permit replacement of existing output.
#' @return The HTML file path, invisibly.
#' @seealso \code{\link{cubit}}, \code{\link{CUBiT}}, \code{\link{exportCUB}}
#' @family reporting tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' out <- tempfile(fileext = ".html")
#' cubitReport(cubit(dna), out)
#' file.exists(out)
cubitReport <- function(x,file="cubit.html",overwrite=FALSE) {
    if(file.exists(file) && !overwrite) stop("Output exists.")
    a <- .result_tables(x)
    esc <- function(z) gsub(">","&gt;",gsub("<","&lt;",gsub("&","&amp;",z,fixed=TRUE),
                           fixed=TRUE),fixed=TRUE)
    html <- c('<!doctype html><meta charset="utf-8"><title>cubit analysis</title>',
       '<style>body{font:15px system-ui;margin:3%;color:#173344}div{overflow:auto;max-height:32em}th{position:sticky;top:0;background:#095f62;color:white}td,th{padding:6px;text-align:left;white-space:nowrap}tr:nth-child(even){background:#edf6f6}</style>',
       '<h1>Codon usage analysis</h1>',
       '<p>Check quality before interpreting summaries. NA indicates unavailable estimates. Codon bias tests alone cannot distinguish mutation from selection.</p>')
    if(!is.null(x$gene_coverage)) html <- c(html,sprintf(
        '<p>%d complete panels. Genes lists individual passing sequences. The included column marks complete panels.</p>',length(x$retained)))
    for(k in names(a)) {
        d <- a[[k]]
        if(grepl("^gene_[0-9]+_",k) && !grepl("_(name|summary|global|pr2|enc|sensitivity)$",k)) next
        rows <- if(nrow(d)) apply(d,1,function(v) paste0("<tr><td>",paste(esc(v),collapse="</td><td>"),"</td></tr>"))
        html <- c(html,paste0("<h2>",esc(k),"</h2><div><table><thead><tr><th>",
            paste(esc(names(d)),collapse="</th><th>"),"</th></tr></thead><tbody>"),rows,"</tbody></table></div>")
    }
    writeLines(enc2utf8(html),file,useBytes=TRUE)
    invisible(file)
}

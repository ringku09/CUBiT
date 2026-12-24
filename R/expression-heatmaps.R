# Rows are probe IDs. Columns are samples. Do not guess probe-to-gene mappings.
#' Align expression columns to treatment metadata
#' @noRd
.expression_input <- function(x,meta,ids,groups=NULL) {
    x <- as.matrix(x)
    meta <- as.data.frame(meta)
    if(!is.numeric(x) || any(!is.finite(x)) || !length(ids) ||
       is.null(rownames(x)) || anyDuplicated(rownames(x)) ||
       !all(ids %in% rownames(x)) || ncol(x)!=nrow(meta))
        stop("Supply finite probe-by-sample data, matching metadata and existing probe IDs.")
    if(!is.null(meta$sample_id)) rownames(meta) <- as.character(meta$sample_id)
    if(!is.null(colnames(x)) && !identical(rownames(meta),as.character(seq_len(nrow(meta))))) {
        if(anyDuplicated(colnames(x)) || !setequal(colnames(x),rownames(meta)))
            stop("Metadata IDs must match sample columns.")
        meta <- meta[colnames(x),,drop=FALSE]
    }
    if(!"compound" %in% names(meta)) meta$compound <- meta$compound_name
    if(!all(c("compound","dose","time") %in% names(meta)) || anyNA(meta[c("compound","dose","time")]))
        stop("Metadata must include compound, dose and time.")
    if(!is.null(groups)) {
        if(!is.list(groups) || is.null(names(groups)) || anyDuplicated(unlist(groups)) ||
           any(!nzchar(names(groups)))) stop("Use named, nonoverlapping compound groups.")
        meta$group <- rep(names(groups),lengths(groups))[match(meta$compound,unlist(groups))]
    } else if(is.null(meta$group)) meta$group <- "All"
    k <- !is.na(meta$group)
    if(!any(k)) stop("No compounds matched.")
    list(x=x[unique(as.character(ids)),k,drop=FALSE],meta=meta[k,,drop=FALSE])
}

#' Compare mean expression by dose, time and compound
#'
#' @param ... Named list of compound groups.
#' @param expr_data Numeric probe-by-sample matrix with row identifiers.
#' @param attr_data Data frame with compound (or compound_name), dose, time and
#'   optional group. Use sample_id or row names to match sample columns, otherwise
#'   supply rows in sample order.
#' @param probe_id Probe identifiers to average across rows.
#' @param organism Optional title label. No external probe mapping is applied.
#' @param com_annotate Display compound labels.
#' @param multicore Compatibility argument. Only FALSE is supported.
#' @param store Save gene_heatmap.pdf in the output directory.
#' @param x_angle Tick label angle in degrees.
#' @param legend_pos Right or bottom, in lowercase.
#' @param tag Optional plot tag.
#' @param tag_size Relative plot tag size.
#' @param output_dir Existing destination directory for a saved PDF.
#' @param error_call Reserved for compatibility.
#' @return A patchwork graphic.
#' @seealso \code{\link{tgx_heatmap}}
#' @family expression heatmaps
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("patchwork", quietly = TRUE)) {
#'   x <- matrix(1:8, 2, dimnames = list(c("g1", "g2"), paste0("s", 1:4)))
#'   a <- data.frame(compound = rep(c("a", "b"), each = 2), dose = "High",
#'                   time = "24 hr", sample_id = colnames(x))
#'   groups <- list(A = "a", B = "b")
#'   gene_heatmap(groups, expr_data = x, attr_data = a, probe_id = "g1")
#' }
gene_heatmap <- function(..., expr_data, attr_data, probe_id, organism=NULL, com_annotate=TRUE,
                         multicore=FALSE, store=FALSE, x_angle=45, legend_pos="right",
                         tag=NULL, tag_size=1, output_dir=NULL, error_call=NULL) {
    .gg()
    if(!requireNamespace("patchwork",quietly=TRUE)) stop("Install patchwork for the two-panel heatmap.")
    if(multicore) stop("Use multicore=FALSE for this in-memory calculation.")
    groups <- list(...)
    if(!length(groups)) groups <- NULL else if(length(groups)==1 && is.list(groups[[1]])) groups <- groups[[1]]
    z <- .expression_input(expr_data,attr_data,probe_id,groups)
    d <- stats::aggregate(list(value=colMeans(z$x)),z$meta[c("compound","dose","time","group")],mean)
    d$dose <- as.factor(d$dose)
    d$time <- as.factor(d$time)
    title <- paste(c(organism,probe_id),collapse=" ")
    time <- compound <- value <- dose <- group <- NULL
    panel <- function(aes,facet) {
        ggplot2::ggplot(d,aes) + ggplot2::geom_tile() +
            ggplot2::facet_grid(facet,scales="free_y",space="free_y") +
            ggplot2::scale_fill_gradient2(low="blue",mid="white",high="red",name="Mean") +
            theme_Publication(tag_size=tag_size) + ggplot2::labs(y=NULL) +
            ggplot2::theme(axis.text.x=ggplot2::element_text(angle=x_angle,hjust=1),
                axis.text.y=if(com_annotate) ggplot2::element_text() else ggplot2::element_blank())
    }
    a <- panel(ggplot2::aes(time,compound,fill=value),group~dose)
    b <- panel(ggplot2::aes(dose,compound,fill=value),group~time)
    p <- patchwork::wrap_plots(a + ggplot2::labs(tag=tag),b,ncol=1,guides="collect") +
        patchwork::plot_annotation(title=title,theme=ggplot2::theme(legend.position=match.arg(legend_pos,c("right","bottom"))))
    if(store) {
        if(is.null(output_dir) || !dir.exists(output_dir)) stop("Supply an existing output_dir.")
        ggplot2::ggsave(file.path(output_dir,"gene_heatmap.pdf"),p,width=9,height=8)
    }
    p
}

#' Plot probe means by treatment with sample group annotations
#'
#' @param group_list Named list of nonoverlapping compound vectors.
#' @param ge_matrix Probe-by-sample expression matrix.
#' @param metadata Data frame with compound (or compound_name), dose, time and
#'   optional group. Use sample_id or row names to match sample columns, otherwise
#'   supply rows in sample order.
#' @param probes Probe row identifiers.
#' @param dose Selected dose labels.
#' @param time Selected time labels.
#' @param names_format Hyphen-separated selection of compound, dose and time fields.
#' @param annotation_compound Add compound annotations.
#' @param annotation_legend Display the annotation legend.
#' @param ... Additional arguments forwarded to the underlying plotting function.
#' @return A pheatmap object.
#' @seealso \code{\link{gene_heatmap}}
#' @family expression heatmaps
#' @export
#' @examples
#' if (requireNamespace("pheatmap", quietly = TRUE)) {
#'   x <- matrix(1:8, 2, dimnames = list(c("g1", "g2"), paste0("s", 1:4)))
#'   a <- data.frame(compound = rep(c("a", "b"), each = 2), dose = "High",
#'                   time = "24 hr", sample_id = colnames(x))
#'   groups <- list(A = "a", B = "b")
#'   tgx_heatmap(groups, x, a, c("g1", "g2"))
#' }
tgx_heatmap <- function(group_list, ge_matrix, metadata, probes, dose="High", time="24 hr",
                        names_format="compound-dose-time", annotation_compound=FALSE,
                        annotation_legend=TRUE, ...) {
    if(!requireNamespace("pheatmap",quietly=TRUE)) stop("Install pheatmap for this plot.")
    z <- .expression_input(ge_matrix,metadata,probes,group_list)
    d <- z$meta
    k <- d$dose %in% dose & d$time %in% time
    if(!any(k)) stop("No samples match dose and time.")
    d <- d[k,,drop=FALSE]
    x <- z$x[,k,drop=FALSE]
    fields <- strsplit(names_format,"-",fixed=TRUE)[[1]]
    if(!length(fields) || !all(fields %in% c("compound","dose","time"))) stop("Invalid names_format.")
    labels <- do.call(paste,c(d[fields],sep="-"))
    if(anyDuplicated(unique(data.frame(labels,d[c("compound","dose","time")]))$labels))
        stop("names_format merges distinct conditions.")
    idx <- split(seq_along(labels),factor(labels,levels=unique(labels)))
    mat <- do.call(cbind,lapply(idx,function(i) rowMeans(x[,i,drop=FALSE])))
    ann <- data.frame(Group=as.character(d$group),Compound=as.character(d$compound))
    ann <- ann[!duplicated(labels),if(annotation_compound) 1:2 else 1,drop=FALSE]
    rownames(ann) <- unique(labels)
    opts <- list(...)
    if(is.null(opts$scale)) opts$scale <- if(ncol(mat)>1 && all(apply(mat,1,stats::sd)>0)) "row" else "none"
    if(is.null(opts$cluster_rows)) opts$cluster_rows <- nrow(mat)>1
    if(is.null(opts$cluster_cols)) opts$cluster_cols <- ncol(mat)>1
    do.call(pheatmap::pheatmap,c(list(mat=mat,annotation_col=ann,annotation_legend=annotation_legend),opts))
}

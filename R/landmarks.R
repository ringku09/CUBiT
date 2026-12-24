# Coordinates use one row per specimen and X1, Y1, Z1, ... column names.
#' Compute requested landmark measurements
#' @noRd
.landmarks <- function(df, what) {
    x <- as.matrix(df)
    n <- ncol(x)/3
    if(!is.numeric(x) || n%%1!=0 || n<2 || !nrow(x) || any(is.infinite(x)))
        stop("Expected numeric 3D landmarks with at least two points.")
    points <- lapply(seq_len(n),function(i) {
        keys <- paste0(c("X","Y","Z"),i)
        if(!all(keys %in% colnames(x))) stop("Expected X1, Y1, Z1, X2, ...")
        x[,keys,drop=FALSE]
    })
    norm <- function(v) sqrt(rowSums(v*v))
    angle <- function(a,b,c) {
        u <- a-b
        v <- c-b
        d <- norm(u)*norm(v)
        z <- rowSums(u*v)/d
        z[d==0 & !is.na(d)] <- NA_real_
        acos(pmin(1,pmax(-1,z)))*180/pi
    }
    label <- function(...) paste(...,collapse=if(n<10) "" else "_")
    out <- list()
    if("distance" %in% what) for(ii in utils::combn(n,2,simplify=FALSE))
        out[[paste0("D",label(ii))]] <- norm(points[[ii[1]]]-points[[ii[2]]])
    if(n<3 && !length(out)) stop("At least three points required.")
    if(n>=3 && any(c("angle","area") %in% what)) {
        triangles <- utils::combn(n,3,simplify=FALSE)
        if("angle" %in% what) for(ii in triangles)
            for(j in list(ii,ii[c(2,1,3)],ii[c(1,3,2)]))
                out[[paste0("A_",label(j))]] <- do.call(angle,points[j])
        if("area" %in% what) for(ii in triangles) {
            u <- points[[ii[2]]]-points[[ii[1]]]
            v <- points[[ii[3]]]-points[[ii[1]]]
            cross <- u[,c(2,3,1),drop=FALSE]*v[,c(3,1,2),drop=FALSE]-
                     u[,c(3,1,2),drop=FALSE]*v[,c(2,3,1),drop=FALSE]
            out[[paste0("Area_",label(ii))]] <- norm(cross)/2
        }
    }
    as.data.frame(out,row.names=rownames(x))
}
#' Measure all Euclidean landmark distances
#'
#' @details Distances use coordinate units and areas use squared units. Angles use
#'   degrees with the vertex at the middle index.
#' @param df Data frame of 3D landmark coordinates in X1, Y1, Z1, X2, Y2, Z2 order
#'   and so on.
#' @return A data frame with one row per specimen and one column per computed
#'   measurement.
#' @seealso \code{\link{compute_angles_only}},
#'   \code{\link{compute_triangle_areas_only}}, \code{\link{compute_geom_features}}
#' @family landmark measurements
#' @export
#' @examples
#' xyz <- data.frame(X1 = 0, Y1 = 0, Z1 = 0, X2 = 3, Y2 = 0, Z2 = 0,
#'                   X3 = 0, Y3 = 4, Z3 = 0)
#' compute_pairwise_distances(xyz)
compute_pairwise_distances <- function(df) .landmarks(df,"distance")
#' Calculate triangle angles in degrees at the middle index
#'
#' @details Distances use coordinate units and areas use squared units. Angles use
#'   degrees with the vertex at the middle index.
#' @param df Data frame of 3D landmark coordinates in X1, Y1, Z1, X2, Y2, Z2 order
#'   and so on.
#' @return A data frame with one row per specimen and one column per computed
#'   measurement.
#' @seealso \code{\link{compute_pairwise_distances}},
#'   \code{\link{compute_triangle_areas_only}}, \code{\link{compute_geom_features}}
#' @family landmark measurements
#' @export
#' @examples
#' xyz <- data.frame(X1 = 0, Y1 = 0, Z1 = 0, X2 = 3, Y2 = 0, Z2 = 0,
#'                   X3 = 0, Y3 = 4, Z3 = 0)
#' compute_angles_only(xyz)
compute_angles_only <- function(df) .landmarks(df,"angle")
#' Calculate triangle areas from 3D landmark coordinates
#'
#' @details Distances use coordinate units and areas use squared units. Angles use
#'   degrees with the vertex at the middle index.
#' @param df Data frame of 3D landmark coordinates in X1, Y1, Z1, X2, Y2, Z2 order
#'   and so on.
#' @return A data frame with one row per specimen and one column per computed
#'   measurement.
#' @seealso \code{\link{compute_pairwise_distances}},
#'   \code{\link{compute_angles_only}}, \code{\link{compute_geom_features}}
#' @family landmark measurements
#' @export
#' @examples
#' xyz <- data.frame(X1 = 0, Y1 = 0, Z1 = 0, X2 = 3, Y2 = 0, Z2 = 0,
#'                   X3 = 0, Y3 = 4, Z3 = 0)
#' compute_triangle_areas_only(xyz)
compute_triangle_areas_only <- function(df) .landmarks(df,"area")
#' Combine distances, angles and triangle areas
#'
#' @details Distances use coordinate units and areas use squared units. Angles use
#'   degrees with the vertex at the middle index.
#' @param df Data frame of 3D landmark coordinates in X1, Y1, Z1, X2, Y2, Z2 order
#'   and so on.
#' @return A data frame with one row per specimen and one column per computed
#'   measurement.
#' @seealso \code{\link{compute_pairwise_distances}},
#'   \code{\link{compute_angles_only}}, \code{\link{compute_triangle_areas_only}}
#' @family landmark measurements
#' @export
#' @examples
#' xyz <- data.frame(X1 = 0, Y1 = 0, Z1 = 0, X2 = 3, Y2 = 0, Z2 = 0,
#'                   X3 = 0, Y3 = 4, Z3 = 0)
#' compute_geom_features(xyz)
compute_geom_features <- function(df) .landmarks(df,c("distance","angle","area"))

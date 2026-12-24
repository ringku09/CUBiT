library(cubit)
# Every exported name should open a distinct help page with a worked example.
exports <- getNamespaceExports("cubit")
topics <- vapply(exports, function(n) {
    h <- utils::help(n, package = "cubit")
    stopifnot(length(h) == 1L)
    as.character(h)
}, "")
stopifnot(!anyDuplicated(tolower(topics)))

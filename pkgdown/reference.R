# Render the same Rd sources as R help, without running online examples.
out <- file.path(".pkgdown-output", "help")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
exports <- sub("^export[(](.*)[)]$", "\\1", grep("^export", readLines("NAMESPACE"), value = TRUE))
links <- setNames(paste0("#", exports), exports)
for (path in list.files("man", pattern = "[.]Rd$", full.names = TRUE)) {
    html <- paste0(tools::file_path_sans_ext(basename(path)), ".html")
    tools::Rd2HTML(path, out = file.path(out, html), Links = links)
}

# Build the cubit website

Use R with knitr, rmarkdown and pkgdown (tested with 2.1.1), Pandoc, and Python 3 with lxml. Run from a clean package checkout with UTF-8 enabled.

```sh
Rscript -e 'install.packages(c("roxygen2","pkgdown","knitr","rmarkdown"), repos="https://cloud.r-project.org")'
Rscript -e 'roxygen2::roxygenise(roclets=c("rd","namespace"),load_code=roxygen2::load_source)'
R CMD INSTALL .
python -m pip install lxml
python pkgdown/build.py
```

Open `docs/index.html` locally. The static site uses relative paths and local assets. GitHub Pages serves `docs/` on the main branch. Review the generated files before committing.

Edit the four guides in `vignettes/`. The builder renders them with pkgdown into `.pkgdown-output/`, reads signatures and argument descriptions from the package help, and groups exported functions by R source file. Edit roxygen2 comments next to the functions in `R/`. Regenerate `man/` and `NAMESPACE` with the command above. The builder uses `pkgdown/reference.R` to include examples and related links directly from R help. When adding a new source group, update the groups in the builder. Reinstall after changing package code and rebuild before deploying. For styling changes alone, run `python pkgdown/build.py --reuse` with existing rendered docs.

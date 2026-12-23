# Build the CUBiT website

Use R with knitr, rmarkdown and pkgdown (tested with 2.1.1), Pandoc, and Python 3 with lxml. Run from a clean package checkout with UTF-8 enabled.

```sh
Rscript -e 'install.packages(c("pkgdown","knitr","rmarkdown"), repos="https://cloud.r-project.org")'
R CMD INSTALL .
python -m pip install lxml
python pkgdown/build.py
```

Open `docs/index.html` locally. The static site uses relative paths and local assets. Keep it private while the package is unpublished. Only the contents of `docs/` are needed for hosting.

Edit the three guides in `vignettes/`. The builder renders them with pkgdown into `.pkgdown-output/`, reads signatures and argument descriptions from the package help, and groups exported functions by R source file. Maintain one short summary per export in `pkgdown/functions.txt`. When adding a new source group, update the groups in the builder. Reinstall after changing package code and rebuild before deploying. For styling changes alone, run `python pkgdown/build.py --reuse` with existing rendered docs.

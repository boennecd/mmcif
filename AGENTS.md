# Package documentation

- Use `vignettes/mmcif.Rmd` as the source for the README and main vignette.
- Put the live badges in the `readme_badges` chunk. Its Pandoc condition
  shows them only in the GitHub README.
- From the package root, run `Rscript vignettes/create-vignette.R` to update
  `README.md`, `vignettes/mmcif.html`, and the README figures.
- To run that script, install mmcif, bench, fastGHQuad, mvtnorm, numDeriv, and
  rmarkdown. Use Pandoc 2.10.1 or later for GitHub math.
- After rendering, verify all three badges in the GitHub README. Check
  that the HTML vignette has no badge images.
- Put each matrix row on a separate source line so GitHub preserves the row
  breaks.

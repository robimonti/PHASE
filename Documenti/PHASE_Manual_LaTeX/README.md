# PHASE 7 manual source

This is the editable LaTeX source of the PHASE 7.2.8 user manual. The original
Overleaf layout, typography, colors, title-page artwork and scientific diagrams
have been retained. `main.tex` is the root document; upload this entire folder
as a ZIP to Overleaf and select `main.tex` as the main file. Compile with pdfLaTeX
and BibTeX.

The obsolete screenshots of the separate PHASE 5/6 `.mlapp` interfaces are no
longer referenced by the document. Those image assets remain in `images/` for
source provenance. Five early PHASE 7 interface screenshots supplied from a
macOS session illustrate the hub and the three sections. A PHASE 7 PSI output
image supplied during the macOS test is included as an operational example,
not as independent scientific validation.

The built PDF is at the repository root as `PHASE_Manual.pdf`.

The 7.2.5 update covers PSI suitability, CSK ground AOIs/DEM normalization, PSI
sub-areas, Radar grid & PS, map zoom, Automatic/Custom models, covariance and
residual controls, query points and current outputs. Historical screenshots are
identified as interface examples. No private test inputs are bundled.

The 7.2.6 update documents the COSMO-SkyMed stack geometry check and the
master selection based on orbit baselines, expected coherence (Hooper et al.,
2007) and AOI weather screening, with the Baselines and weather panel. The
panel is described in the text; no screenshot is included yet.

The 7.2.7 update documents the background order of the automatic
spatio-temporal models (polynomial first, residual planes on what it cannot
describe) and the first-epoch reference of the exported uncertainties.

The 7.2.8 update states that the temporal-only spline uncertainty uses the full
covariance of the spline coefficients.

Local build: run `latexmk -pdf -interaction=nonstopmode
-outdir=/tmp/phase-manual-build main.tex` from this folder with pdfLaTeX/BibTeX.
Copy the verified PDF to the repository root. Release assets include that PDF
and a versioned source ZIP for Overleaf.

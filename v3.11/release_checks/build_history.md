# PDF build history

The first pdflatex attempt stopped before loading paper.tex because the
pdflatex format was absent. Its unedited output is tex_pass1.log. Package
installation was unavailable in this environment (apt state directories were
not accessible and sudo was absent). A cached-only Tectonic attempt stopped
on the missing hyph-cs.tex resource during format generation.

Tectonic 0.17.0 then fetched its required TeX resources and completed two TeX
passes and PDF generation from the unchanged release source. The final TeX
log is tectonic_final.log; it contains no warnings, overfull/underfull boxes
or missing characters. The resulting paper.pdf was copied without editing
to GST_v3.11_EN.pdf. No mathematical source or layout settings were changed
to accommodate the compiler. The six-page PDF was rendered and visually
checked; font embedding, link targets and source differences were checked.

Command, executed from the task workspace:

    tectonic --keep-logs --keep-intermediates --reruns 1 --outdir tex_build release/paper.tex

The README's two-pass pdflatex command remains valid on a configured TeX
installation. PDF bytes can vary with compiler, font packaging and timestamps.
Reproducibility of the mathematical evidence is a separate four-command check.

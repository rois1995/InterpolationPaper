LATEXMK ?= latexmk
CLASS_FILES := cas-sc.cls cas-common.sty
SUBMISSION_TEX := submission/author_details.tex submission/author_declarations.tex
# Frozen figure and table inputs are supplied with the manuscript.
MANUSCRIPT_DATA := generated/reassessed_rans_integrals.csv

.PHONY: all clean distclean
all: paper.pdf

paper.pdf: paper.tex $(wildcard submission/figures/Figure_*.pdf) $(CLASS_FILES) $(SUBMISSION_TEX) References.bib $(MANUSCRIPT_DATA)
	$(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error paper.tex

clean:
	$(LATEXMK) -c paper.tex

# Keep the supplied data so the paper remains buildable after cleaning.
distclean: clean
	rm -f paper.pdf

all: memesuite-yr2.pdf

REFS = ~/refs/refs.bib

# Targets for this directory.
memesuite-yr2.bbl: memesuite-yr2.tex \
	$(REFS)

%.bbl: %.tex
	latex $*
	latex $*
	bibtex $*

%.dvi: %.bbl
	latex $*
	latex $*

%.pdf: %.dvi
	dvipdf $*.dvi

# Clean up.
clean:
	rm -f *.aux *.log *.blg *.dvi *.bbl *.ps memesuite-yr2.pdf

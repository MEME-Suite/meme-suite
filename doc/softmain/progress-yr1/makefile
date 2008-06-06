all: memesuite-yr1.pdf

REFS = ~/refs/refs.bib

# Targets for this directory.
memesuite-yr1.bbl: memesuite-yr1.tex \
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
	rm -f *.aux *.log *.blg *.dvi *.bbl *.ps memesuite-yr1.pdf

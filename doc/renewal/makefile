all: meme-renewal.pdf

# The location of the bibliography.
REFS = $(HOME)/refs/refs.bib

# The primary target.
meme-renewal.bbl: meme-renewal.tex \
	$(REFS)

# Get rid of the rule that uses TeX.
%.dvi: %.tex

# Define my own rules.
%.eps: %.fig
	fig2dev -L eps $*.fig $*.eps

%.bbl: %.tex \
	$(REFS)
	latex $*
	latex $*
	bibtex $*

%.dvi: %.bbl
	latex $*
	latex $*

%.pdf: %.dvi
	dvipdf $*.dvi
	dvips -o $*.ps $*.dvi


# Clean up.
clean:
	rm -f *.aux *.log *.blg *.dvi *.bbl *.ps

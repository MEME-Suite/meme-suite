all: meme-renewal.pdf \
	cegrant.pdf \
  .svnignore.old

# The location of the bibliography.
# tlb; this should be defined in the BIBINPUTS env variable
# wsn: yes, but BIBINPUTS can be a list of directories.
REFS = $(HOME)/refs/refs.bib

# The primary target.
meme-renewal.bbl: meme-renewal.tex \
	$(REFS)

# Get rid of the rule that uses TeX.
%.dvi: %.tex

# Make Charles' biosketch.
cegrant.dvi: cegrant.tex
	latex cegrant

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
	dvipdf -sPAPERSIZE=letter $*.dvi
	dvips $* -o $*.ps

#Update SVN svn:ignore property
.svnignore.old:.svnignore
	svn propset svn:ignore -F .svnignore .
	cp .svnignore .svnignore.old

# Clean up.
clean:
	rm -f *.aux *.log *.blg *.dvi *.bbl *.ps *.toc cegrant.pdf meme-renewal.pdf

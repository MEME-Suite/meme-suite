all: meme-renewal.pdf \
	cegrant.pdf \
  .svnignore.old

# The location of the bibliography.
# tlb; this should be defined in the BIBINPUTS env variable
# wsn: yes, but BIBINPUTS can be a list of directories.
REFS = $(HOME)/refs/refs.bib

FIGURES = align-logo.eps \
	qq-plot.eps \
	lmo2_pfaat.epsi \
	glam2.motif.new.eps \
	plot-usage.users.meme.eps \
	plot-usage.runs.meme.eps \
	p53.eps \
	K4_Dist_Filtering_Comparison_klf4.eps \
	KnownGene_Comparison_Klf4.eps \
	schematic.eps \
	weng.eps \
	hartemink.eps \
	frith.eps

# The primary target.
meme-renewal.bbl: meme-renewal.tex \
	$(FIGURES) \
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

%.ps: %.dvi
	dvips -t letter $* -o $*.ps

%.pdf: %.ps
	ps2pdf -sPAPERSIZE=letter $*.ps

#Update SVN svn:ignore property
.svnignore.old:.svnignore
	svn propset svn:ignore -F .svnignore .
	cp .svnignore .svnignore.old

# Clean up.
clean:
	rm -f *.aux *.log *.blg *.dvi *.bbl *.ps *.toc

## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.3  2005/12/16 21:50:39  nadya
## # always install files in tests/
## #
## # Revision 1.2  2005/08/20 04:13:39  nadya
## # add missing tests results
## #
## # Revision 1.1.1.1  2005/07/31 19:35:29  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

if METAMEME
## Call additional Makefiles in child directories
SUBDIRS = common clustalw2fasta draw-mhmm mast meme mhmm mhmms motiph \
          scaffold tomtom gomo web
else
SUBDIRS = common mast meme
endif

DATAFILES = \
  adh.s \
  crp0.s \
  farntrans5.s \
  INO_up800.s \
  lex0.s \
  lipocalin.s \
  mini-drosoph.s \
  noq.s

# If .svnignore file doesn't exist
# create an empty one
.svnignore:
	if [ -e .svn ] ; then touch .svnignore ; fi

# Update SVN svn:ignore property
# If .svnignore exists and longer then 0 bytes.
.svnignore.old:.svnignore
	if [ -e .svn ] ; \
  then \
    if [ -s .svnignore ] ; \
    then \
      svn propset svn:ignore -F .svnignore .  ; \
      cp .svnignore .svnignore.old; \
    fi \
  fi

EXTRA_DIST = $(DATAFILES)

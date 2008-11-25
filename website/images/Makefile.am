## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.3  2006/03/07 23:30:25  nadya
## # merge branches v3_5_1 and v3_5_2 back to the trunk
## #
## # Revision 1.2.6.1  2006/02/23 00:36:12  nadya
## # add gif images for styling with js and css
## #
## # Revision 1.2  2005/08/07 04:45:13  nadya
## # add missing host_logo.png
## #
## # Revision 1.1.1.1  2005/07/25 23:17:43  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

if MEME
MEME_IMAGES = \
  acb_logo.png \
  base.gif \
  bkg.jpg \
  blankpixel.gif \
  cbrc_logo.png \
  empty.gif \
  flowchart.gif \
  folder.gif \
  folderopen.gif \
  gomo.png \
  host_logo.png \
  join.gif \
  joinbottom.gif \
  line.gif \
  mast.png \
  meme.png \
  memesuite.png \
  memesuite.eps \
  memesuite.fig \
  minus.gif \
  minusbottom.gif \
  nbcr_logo_trans.gif \
  ncrr_logo.gif \
  page.gif \
  pasteur_logo.png \
  plus.gif \
  plusbottom.gif \
  sdsc_logo.png \
  ucsd_logo.png \
  uq_logo.png \
  UWlogo150p.gif

if WEBSITE
memeimgdir = $(WEBDIR)/images
memeimg_DATA = $(MEME_IMAGES)
endif
endif

if METAMEME
METAMEME_IMAGES = \
  logo_alignment.png \
  mcast-logo.fig \
  mcast-logo.png \
  meta-meme.gif \
  sdsc.gif  

if WEBSITE
metamemeimgdir = $(METAMEME_WEBDIR)/images
metamemeimg_DATA = $(METAMEME_IMAGES)
endif
endif

# If .svnignore file doesn't exist
# create an empty one
.svnignore:
	touch .svnignore

# Update SVN svn:ignore property
# If .svnignore exists and longer then 0 bytes.
.svnignore.old:.svnignore
	if [ -s .svnignore ] ; \
  then \
    svn propset svn:ignore -F .svnignore .  ; \
    cp .svnignore .svnignore.old; \
  fi

svndir=$(prefix)
nodist_svn_DATA = .svnignore.old

EXTRA_DIST = $(MEME_IMAGES) $(METAMEME_IMAGES)

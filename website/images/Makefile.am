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
		    bkg.jpg \
	            mast.png \
	            meme.png \
	            memesuite.png \
	            memesuite.eps \
	            memesuite.fig \
                    cbrc_logo.png \
		    glam2_logo.png \
		    glam2scan_logo.png \
	            nbcr_logo.png \
	            pasteur_logo.png \
	            sdsc_logo.png \
	            ucsd_logo.png \
	            host_logo.png \
	            uq_logo.png \
	            base.gif \
	            blankpixel.gif \
	            empty.gif \
                    flowchart.gif \
	            folder.gif \
	            folderopen.gif \
	            join.gif \
	            joinbottom.gif \
	            line.gif \
	            minus.gif \
	            minusbottom.gif \
	            page.gif \
	            plus.gif \
	            plusbottom.gif

if WEBSITE
memeimgdir = $(WEBDIR)/images
memeimg_DATA = $(MEME_IMAGES)
endif
endif

if METAMEME
METAMEME_IMAGES = mcast-logo.png \
                  meta-meme.gif \
                  mcast-logo.fig \
                  logo_alignment.png \
                  sdsc.gif  \
		  tomtom_logo.png

if WEBSITE
metamemeimgdir = $(METAMEME_WEBDIR)/images
metamemeimg_DATA = $(METAMEME_IMAGES)
endif
endif


EXTRA_DIST = $(MEME_IMAGES) $(METAMEME_IMAGES)

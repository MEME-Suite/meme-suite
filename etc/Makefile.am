## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.12  2006/03/07 23:30:17  nadya
## # merge branches v3_5_1 and v3_5_2 back to the trunk
## #
## # Revision 1.11.6.1  2006/03/01 18:23:06  nadya
## # add startup items for MacOS X
## #
## # Revision 1.11  2005/12/13 00:58:10  nadya
## # make creation of startup script conditional
## #
## # Revision 1.10  2005/10/25 21:25:20  nadya
## # make LOGS/ location configurable during "configure" step
## #
## # Revision 1.9  2005/10/13 21:15:51  nadya
## # move meme-explanation.html to etc/ to allow html conversion without installing web site
## #
## # Revision 1.8  2005/10/05 05:54:36  nadya
## # always put files in etc/. Needed for man-like output
## #
## # Revision 1.7  2005/09/26 23:15:16  nadya
## # add startup scripts for linux and solaris.
## #
## # Revision 1.6  2005/09/23 20:07:06  nadya
## # change $< to $? in target rules. Some make variants on solaris
## # don't understand former.
## #
## # Revision 1.5  2005/08/31 04:53:52  nadya
## # move usage info from mast.txt to mast.doc
## # add target mast.doc to Makefile.am
## #
## # Revision 1.4  2005/08/24 04:33:05  nadya
## # use MEME_DB for database location. Given as an option to configure
## #
## # Revision 1.3  2005/08/14 20:04:32  nadya
## # change $$@ target dependency. Does not work with some verisons of make
## #
## # Revision 1.2  2005/08/10 20:12:00  nadya
## # add environment setting scripts
## #
## # Revision 1.1.1.1  2005/07/29 23:37:56  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

APPCONFIGDIR = $(prefix)/etc
SEDSPEC = \
	-e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	-e 's%@MEMEDB@%$(MEME_DB)%' \
	-e 's%@MEMELOGS@%$(MEME_LOGS)%' \
	-e 's%@SITE_URL@%$(URL)%'
	
SED_MEME_OPAL = -e 's%@BINARYLOCATION@%$(MEME_BINARY)%'
SED_MAST_OPAL = -e 's%@BINARYLOCATION@%$(MAST_BINARY)%'
SED_GLAM2_OPAL = -e 's%@BINARYLOCATION@%$(GLAM2_BINARY)%'
SED_GLAM2SCAN_OPAL = -e 's%@BINARYLOCATION@%$(GLAM2SCAN_BINARY)%'

MEME_BINARY_DIR = $(prefix)/bin

SEDBIN = \
	-e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	-e 's%@BINARYDIR@%$(MEME_BINARY_DIR)%' \
	-e 's%@APPCONFIGDIR@%$(APPCONFIGDIR)%' \
	-e 's%@MEMEDB@%$(MEME_DB)%'

SHELLFILES_IN = \
   meme.sh.in \
   meme.csh.in \
   meme-mast.sh.in \
   mast.sh.in \
   glam2.sh.in \
   glam2scan.sh.in

STARTUP_IN = \
    meme.linux.in \
    meme.solaris.in \
    meme.irix.in \
    meme.darwin.in \
    StartupParameters.plist

ETCFILES_IN = \
    meme.xsl.in

ETCFILES = \
    bkg.jpg \
    template.eps \
    template.svg \
    mast_db.list \
    mast_db_names \
    mast_upstream_db.list \
    prior1.plib \
    prior30.plib \
    meme.doc \
    mast.doc \
    meme.xsl \
    hmm-text.xsl \
    meme-explanation.html \
    meme_config.xml \
    mast_config.xml \
    glam2_config.xml \
    glam2scan_config.xml

if WANT_STARTUP
if WANT_DARWIN
STARTUP = Meme 
PLIST = StartupParameters.plist
else
STARTUP = meme.$(MACHID)
endif
endif

etcdir=$(sysconfdir)
install-data-hook:
if WEBSERVICE
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=MEME_${VERSION} -DappConfig=${APPCONFIGDIR}/meme_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=MAST_${VERSION} -DappConfig=${APPCONFIGDIR}/mast_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=GLAM2_${VERSION} -DappConfig=${APPCONFIGDIR}/glam2_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=GLAM2SCAN_${VERSION} -DappConfig=${APPCONFIGDIR}/glam2scan_config.xml
endif

etc_SCRIPTS = meme.sh meme.csh meme-mast.sh mast.sh glam2.sh glam2scan.sh
etc_DATA = $(ETCFILES)

startupdir = $(sysconfdir)/startup
startup_SCRIPTS = $(STARTUP) $(PLIST)

meme.sh: meme.sh.in
	$(SED) $(SEDSPEC) $? > $@

meme.csh: meme.csh.in
	$(SED) $(SEDSPEC) $? > $@

meme.$(MACHID): meme.$(MACHID).in
	$(SED) $(SEDSPEC) $? > $@

Meme: meme.darwin.in
	$(SED) $(SEDSPEC) $? > $@
	
meme_config.xml: meme_config.xml.in
	$(SED) $(SED_MEME_OPAL) $? > $@

meme.xsl: meme.xsl.in
	$(SED) $(SEDSPEC) $? > $@
meme-mast.sh: meme-mast.sh.in
	$(SED) $(SEDBIN) $? > $@

mast_config.xml: mast_config.xml.in
	$(SED) $(SED_MAST_OPAL) $? > $@

mast.sh: mast.sh.in
	$(SED) $(SEDBIN) $? > $@

glam2_config.xml: glam2_config.xml.in
	$(SED) $(SED_GLAM2_OPAL) $? > $@

glam2.sh: glam2.sh.in
	$(SED) $(SEDBIN) $? > $@

glam2scan_config.xml: glam2scan_config.xml.in
	$(SED) $(SED_GLAM2SCAN_OPAL) $? > $@

glam2scan.sh: glam2scan.sh.in
	$(SED) $(SEDBIN) $? > $@

CLEANFILES = meme.sh meme.csh meme.$(MACHID) Meme meme.xsl \
             meme_config.xml mast_config.xml glam2_config.xml \
	     meme-mast.sh mast.sh glam2.sh glam2scan.sh glam2scan_config.xml

EXTRA_DIST = $(SHELLFILES_IN) $(ETCFILES) $(STARTUP_IN) $(ETCFILES_IN) \
             meme_config.xml.in mast_config.xml.in glam2_config.xml.in \
             glam2scan_config.xml.in

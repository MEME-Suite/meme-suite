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

MEME_BINARY_DIR = $(prefix)/bin
FIMO_BINARY = $(sysconfdir)/fimo.sh
GLAM2_BINARY = $(sysconfdir)/glam2.sh
GLAM2SCAN_BINARY = $(sysconfdir)/glam2scan.sh
MAST_BINARY = $(sysconfdir)/mast.sh
MEME_BINARY = $(sysconfdir)/meme-mast.sh

SEDSPEC = \
	-e 's%@MEMEDIR@%$(prefix)%' \
	-e 's%@MEMEDB@%$(MEME_DB)%' \
	-e 's%@MEMELOGS@%$(MEME_LOGS)%' \
	-e 's%@SITE_URL@%$(URL)%'
	
SEDBIN = \
	-e 's%@MEMEDIR@%$(prefix)%' \
	-e 's%@MEMEDB@%$(MEME_DB)%' \
	-e 's%@MEMELOGS@%$(MEME_LOGS)%' \
	-e 's%@BINARYDIR@%$(bindir)%' \
	-e 's%@APPCONFIGDIR@%$(sysconfdir)%'

SED_FIMO_OPAL = -e 's%@BINARYLOCATION@%$(FIMO_BINARY)%'
SED_GLAM2_OPAL = -e 's%@BINARYLOCATION@%$(GLAM2_BINARY)%'
SED_GLAM2SCAN_OPAL = -e 's%@BINARYLOCATION@%$(GLAM2SCAN_BINARY)%'
SED_MAST_OPAL = -e 's%@BINARYLOCATION@%$(MAST_BINARY)%'
SED_MEME_OPAL = -e 's%@BINARYLOCATION@%$(MEME_BINARY)%'


SHELLFILES_IN = \
  fimo.sh.in \
  glam2.sh.in \
  glam2scan.sh.in \
  mast.sh.in \
  meme-mast.sh.in

ETCFILES = \
    bkg.jpg \
    cisml.css \
    hmm-text.xsl \
    mast.doc \
    mast_db_names.csv \
    mast_upstream_db.list \
    meme.doc \
    prior1.plib \
    prior30.plib \
    template.eps \
    template.svg

meme.doc: ../doc/meme.html
	lynx -dump ../doc/meme.html > meme.doc

mast.doc: ../doc/mast.html
	lynx -dump ../doc/mast.html > mast.doc

etcdir=$(sysconfdir)
install-data-hook:
if WEBSERVICE
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=FIMO_${VERSION} -DappConfig=${sysconfdir}/fimo_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=MEME_${VERSION} -DappConfig=${sysconfdir}/meme_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=MAST_${VERSION} -DappConfig=${sysconfdir}/mast_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=GLAM2_${VERSION} -DappConfig=${sysconfdir}/glam2_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=GLAM2SCAN_${VERSION} -DappConfig=${sysconfdir}/glam2scan_config.xml
endif

uninstall-hook:
if WEBSERVICE
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=FIMO_${VERSION} -DappConfig=${sysconfdir}/fimo_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=MEME_${VERSION} -DappConfig=${sysconfdir}/meme_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=MAST_${VERSION} -DappConfig=${sysconfdir}/mast_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=GLAM2_${VERSION} -DappConfig=${sysconfdir}/glam2_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=GLAM2SCAN_${VERSION} -DappConfig=${sysconfdir}/glam2scan_config.xml
endif

etc_SCRIPTS = fimo.sh glam2.sh glam2scan.sh mast.sh meme-mast.sh 

etc_DATA = \
  $(ETCFILES) \
  fimo-to-gff.xsl \
  fimo-to-html.xsl \
  fimo-to-text.xsl \
  fimo_config.xml \
  glam2_config.xml \
  glam2scan_config.xml \
  mast_config.xml \
  meme_config.xml \
  meme.xsl

fimo.sh: fimo.sh.in Makefile
	$(SED) $(SEDBIN) fimo.sh.in > $@

fimo_config.xml: fimo_config.xml.in Makefile
	$(SED) $(SED_FIMO_OPAL) fimo_config.xml.in > $@

glam2.sh: glam2.sh.in Makefile
	$(SED) $(SEDBIN) glam2.sh.in > $@

glam2_config.xml: glam2_config.xml.in Makefile
	$(SED) $(SED_GLAM2_OPAL) glam2_config.xml.in > $@

glam2scan_config.xml: glam2scan_config.xml.in Makefile
	$(SED) $(SED_GLAM2SCAN_OPAL) glam2scan_config.xml.in > $@

glam2scan.sh: glam2scan.sh.in Makefile
	$(SED) $(SEDBIN) glam2scan.sh.in > $@

mast.sh: mast.sh.in Makefile
	$(SED) $(SEDBIN) mast.sh.in > $@

mast_config.xml: mast_config.xml.in Makefile
	$(SED) $(SED_MAST_OPAL) mast_config.xml.in > $@

meme.xsl: meme.xsl.in Makefile
	$(SED) $(SEDSPEC) meme.xsl.in > $@

meme_config.xml: meme_config.xml.in Makefile
	$(SED) $(SED_MEME_OPAL) meme_config.xml.in > $@

meme-mast.sh: meme-mast.sh.in Makefile
	$(SED) $(SEDBIN) meme-mast.sh.in > $@

DATABASE_FILES = \
  db_ensembl.csv \
  db_genbank_bacteria.csv \
  db_genbank_fungi.csv \
  db_general.csv \
  db_other_genomes.csv \
  db_upstream.csv \
  mast_db_names.csv

CLEANFILES = fimo.sh fimo_config.xml glam2.sh glam2_config.xml \
             glam2scan.sh glam2scan_config.xml mast.sh mast_config.xml \
             meme.xsl meme_config.xml meme-mast.sh 

EXTRA_DIST = $(SHELLFILES_IN) $(ETCFILES) $(DATABASE_FILES) \
             fimo_config.xml.in glam2_config.xml.in glam2scan_config.xml.in \
             mast_config.xml.in meme_config.xml.in meme.xsl.in \
             fimo-to-html.xsl fimo-to-text.xsl fimo-to-gff.xsl

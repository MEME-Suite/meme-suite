##
## Process this file with automake to produce Makefile.in
##

AUTOMAKE_OPTIONS = no-dependencies

DATABASE_FILES = \
  db_general.csv \
  db_other_genomes.csv

SOURCE_CONFIG_FILES = \
  ame_config.xml.in \
  centrimo_config.xml.in \
  dreme_config.xml.in \
  fimo_config.xml.in \
  glam2_config.xml.in \
  glam2scan_config.xml.in \
  gomo_config.xml.in \
  mast_config.xml.in \
  mcast_config.xml.in \
  meme-chip_config.xml.in \
  meme_config.xml.in \
  spamo_config.xml.in \
  tomtom_config.xml.in

BUILT_CONFIG_FILES = \
  ame_config.xml \
  centrimo_config.xml \
  dreme_config.xml \
  fimo_config.xml \
  glam2_config.xml \
  glam2scan_config.xml \
  gomo_config.xml \
  mast_config.xml \
  mcast_config.xml \
  meme-chip_config.xml \
  meme_config.xml \
  spamo_config.xml \
  tomtom_config.xml

SOURCE_ETC_FILES = \
  constants.js.in \
  constants.xsl.in \
  dreme-to-html.css \
  dreme-to-html.js \
  logging.conf.in \
  mast-to-html.css \
  mast-to-html.js \
  spamo-to-html.css \
  spamo-to-html.js \
  spamo_graph.js \
  tomtom-to-html.css \
  tomtom.to-html.js \
  xsl-wrapper.in

NORMAL_ETC_FILES = \
  ame_template.html \
  ame_template.css \
  ame_template.js \
  beadstring.xsl \
  bkg.jpg \
  block-diagram.xsl \
  centrimo_graph.js \
  centrimo_template.html \
  centrimo_template.css \
  centrimo_template.js \
  cisml.css \
  cisml-to-gff3.xsl \
  cisml-to-html.xsl \
  cisml-to-text.xsl \
  delay_draw.js \
  dreme-to-html.xsl \
  dreme-to-text.xsl \
  eps_context.js \
  fimo-to-gff3.xsl \
  fimo-to-html.xsl \
  fimo-to-text.xsl \
  gomo-to-html.xsl \
  help.gif \
  hmm-text.xsl \
  job_status.tmpl \
  mast-to-html.xsl \
  mcast-to-gff3.xsl \
  mcast-to-html.xsl \
  mcast-to-text.xsl \
  mcast-to-wiggle.xsl \
  meme.css \
  meme_template.html \
  meme_template.css \
  meme_template.js \
  meme-chip_template.html \
  meme-chip_template.css \
  meme-chip_template.js \
  meme.doc \
  motif_logo.js \
  prior1.plib \
  prior30.plib \
  spamo_template.eps \
  spamo-to-html.xsl \
  template.eps \
  template.svg \
  tomtom-to-html.xsl \
  utilities.js

BUILT_ETC_FILES = \
  constants.js \
  constants.xsl \
  delay_draw.js.xsl \
  dreme-to-html.css.xsl \
  dreme-to-html.js.xsl \
  logging.conf \
  mast-to-html.css.xsl \
  mast-to-html.js.xsl \
  meme.css.xsl \
  motif_logo.js.xsl \
  spamo-to-html.css.xsl \
  spamo-to-html.js.xsl \
  spamo_graph.js.xsl \
  tomtom-to-html.css.xsl \
  tomtom-to-html.js.xsl \
  utilities.js.xsl

%.xsl: %
	$(SED) 's/tname/$?/' xsl-wrapper.in | $(SED) '5r $?' > $@

%_config.xml: %_config.xml.in
	$(SED) -e 's%@SERVICE_VERSION@%$(VERSION)%' -e 's%@SERVICE_DIR@%$(bindir)%' $? > $@

SED_URLS = -e 's%@SITE_URL@%$(URL)%' -e 's%@AMIGO_URL@%$(GOSERVER_URL)%'

constants.js: constants.js.in
	$(SED) $(SED_URLS) $? > $@

constants.xsl: constants.xsl.in
	$(SED) $(SED_URLS) $? > $@

logging.conf: logging.conf.in 
	$(SED) $(SED_URLS) $? > $@

etcdir=$(sysconfdir)

etc_DATA = $(DATABASE_FILES) $(BUILT_CONFIG_FILES) $(NORMAL_ETC_FILES) $(BUILT_ETC_FILES)
 
CLEANFILES = $(BUILT_CONFIG_FILES) $(BUILT_ETC_FILES)

EXTRA_DIST = $(DATABASE_FILES) $(SOURCE_ETC_FILES) $(NORMAL_ETC_FILES) $(SOURCE_CONFIG_FILES)



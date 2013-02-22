## $Id$
##
## Process this file with automake to produce Makefile.in

AUTOMAKE_OPTIONS = no-dependencies

SUBDIRS = src scripts tests website doc etc

BUILT_SOURCES = ARCHIVE_REVISION ARCHIVE_DATE
EXTRA_DIST = ARCHIVE_REVISION ARCHIVE_DATE

# Note unlike the dist-hook we use the current revision and date
ARCHIVE_DATE:
	date > ARCHIVE_DATE

ARCHIVE_REVISION:
	hg log -r . --template "{node}\n" > ARCHIVE_REVISION

install-data-hook: dbdir
if WEBSERVICE
	@echo "*******************************************************************************"
	@echo "*********** Remember to run 'make deploy' to deploy the webservice. ***********"
	@echo "*******************************************************************************"
endif

dbdir:
	mkdir -p $(MEME_DB)

install-data-local:
	mkdir -p $(MEME_LOGS)
	chmod a+w $(MEME_LOGS)

distdir = $(PACKAGE)_$(VERSION)

distclean-local: clean-local
clean-local: clean-ac
clean-ac:
	rm -rf autom4te.cache

test:
	cd scripts; $(MAKE) check

# Do not include .hg directories in the distribution
# Update the release version and date to be the branch creation date.
# This works on the assumption that "make dist" will be run from a branch
# specifically created for the release.
dist-hook:
	rm -rf `find $(distdir) -name .hg`
	chmod u+w $(distdir)/ARCHIVE_REVISION $(distdir)/ARCHIVE_DATE
	hg log -r "min(branch(.))" --template "{node}\n" > $(distdir)/ARCHIVE_REVISION
	hg log -r "min(branch(.))" --template "{date|date}\n" > $(distdir)/ARCHIVE_DATE


deploy:
if WEBSERVICE
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=CENTRIMO_${VERSION} -DappConfig=${sysconfdir}/centrimo_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=DREME_${VERSION} -DappConfig=${sysconfdir}/dreme_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=FIMO_${VERSION} -DappConfig=${sysconfdir}/fimo_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=GOMO_${VERSION} -DappConfig=${sysconfdir}/gomo_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=MAST_${VERSION} -DappConfig=${sysconfdir}/mast_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=MCAST_${VERSION} -DappConfig=${sysconfdir}/mcast_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=MEME_${VERSION} -DappConfig=${sysconfdir}/meme_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=MEMECHIP_${VERSION} -DappConfig=${sysconfdir}/meme-chip_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=GLAM2_${VERSION} -DappConfig=${sysconfdir}/glam2_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=GLAM2SCAN_${VERSION} -DappConfig=${sysconfdir}/glam2scan_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=TOMTOM_${VERSION} -DappConfig=${sysconfdir}/tomtom_config.xml
	$(ANT) -f $(OPAL_XML) deploy -DserviceName=SPAMO_${VERSION} -DappConfig=${sysconfdir}/spamo_config.xml
else
	@echo "This is not a webservice installation, the 'make deploy' step is not required."
endif

undeploy:
if WEBSERVICE
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=CENTRIMO_${VERSION} -DappConfig=${sysconfdir}/centrimo_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=DREME_${VERSION} -DappConfig=${sysconfdir}/dreme_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=FIMO_${VERSION} -DappConfig=${sysconfdir}/fimo_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=GOMO_${VERSION} -DappConfig=${sysconfdir}/gomo_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=MAST_${VERSION} -DappConfig=${sysconfdir}/mast_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=MCAST_${VERSION} -DappConfig=${sysconfdir}/mcast_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=MEME_${VERSION} -DappConfig=${sysconfdir}/meme_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=MEMECHIP_${VERSION} -DappConfig=${sysconfdir}/meme-chip_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=GLAM2_${VERSION} -DappConfig=${sysconfdir}/glam2_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=GLAM2SCAN_${VERSION} -DappConfig=${sysconfdir}/glam2scan_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=TOMTOM_${VERSION} -DappConfig=${sysconfdir}/tomtom_config.xml
	$(ANT) -f $(OPAL_XML) undeploy -DserviceName=SPAMO_${VERSION} -DappConfig=${sysconfdir}/spamo_config.xml
else
	@echo "This is not a webservice installation, the 'make undeploy' step is not required."
endif

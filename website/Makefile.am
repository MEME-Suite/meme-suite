## $Id$
##
## Process this file with automake to produce Makefile.in
##
#

AUTOMAKE_OPTIONS = no-dependencies

if WEBSITE
SUBDIRS = doc html cgi-bin images scripts

## If we are building the web application, build each
## of the child subdirectories.
# Make some directories needed by the web application
install-data-local:
	mkdir -p $(WEBDIR)/output
	chmod a+w $(WEBDIR)/output
	touch $(WEBDIR)/output/index.html	# prevent dir listing
	mkdir -p $(WEBDIR)/logs
	chmod a+w $(WEBDIR)/logs
	mkdir -p $(WEBDIR)/queue
	chmod a+w $(WEBDIR)/queue
	mkdir -p $(WEBDIR)/user-files
	chmod a+w $(WEBDIR)/user-files

else
if WEBSERVICE
SUBDIRS = scripts cgi-bin
else
SUBDIRS = scripts 
endif
endif


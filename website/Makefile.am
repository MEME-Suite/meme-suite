## $Id$
##
## Process this file with automake to produce Makefile.in
##
#

AUTOMAKE_OPTIONS = no-dependencies

if WEBSITE
SUBDIRS = html cgi-bin images scripts
if METAMEME
## If we are building the web application, build each
## of the child subdirectories.
# Make some directories needed by the web application
install-data-local:
	mkdir -p $(METAMEME_WEBDIR)/output
	chmod a+w $(METAMEME_WEBDIR)/output
	touch $(METAMEME_WEBDIR)/output/index.html	# prevent dir listing
	mkdir -p $(METAMEME_WEBDIR)/logs
	chmod a+w $(METAMEME_WEBDIR)/logs
	mkdir -p $(METAMEME_WEBDIR)/queue
	chmod a+w $(METAMEME_WEBDIR)/queue
	mkdir -p $(METAMEME_WEBDIR)/user-files
	chmod a+w $(METAMEME_WEBDIR)/user-files
endif

else
SUBDIRS = scripts 
endif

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



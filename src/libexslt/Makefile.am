if BUILD_LIBXSLT
noinst_LTLIBRARIES = libexslt.la

exsltincdir = $(includedir)/libexslt

exsltinc_HEADERS = \
	exslt.h \
	exsltconfig.h \
	exslt.h \
	exsltconfig.h \
	exsltexports.h

libexslt_la_SOURCES = \
	exslt.c \
	common.c \
	math.c \
	sets.c \
	functions.c \
	strings.c \
	date.c \
	saxon.c \
	libexslt.h \
	dynamic.c

libexslt_la_CFLAGS = \
	$(AM_CFLAGS) \
	$(LIBXML2_CFLAGS) \
	$(LIBXSLT_CFLAGS) \
	-DHAVE_MATH_H \
	-I$(top_srcdir)/src \
	-I$(top_srcdir)/src/libxml2/include \
	-I$(top_srcdir)/src/libxslt

libexslt_la_LIBADD = $(LIBXML2_LIBS) $(LIBXSLT_LIBS)

EXTRA_DIST = 

endif

## Process this file with automake to produce Makefile.in

noinst_LTLIBRARIES = libwiggle.la

INCLUDES = -I@srcdir@

# We don't control this code so turn off warnings.
libwiggle_la_CFLAGS =  $(AM_CFLAGS) -w
libwiggle_la_LIBADD =  $(ICONV_LIBS) 
libwiggle_la_SOURCES = \
	bPlusTree.c \
	basicBed.c \
	bbiRead.c \
	bbiWrite.c \
	bigBed.c \
	bwgQuery.c \
	cheapcgi.c \
	cirTree.c \
	common.c \
	dystring.c \
	errabort.c \
	hash.c \
	linefile.c \
	localmem.c \
	net.c \
	obscure.c \
	options.c \
	pipeline.c \
	rangeTree.c \
	sqlNum.c \
	udc.c

EXTRA_DIST = \
	aliType.h \
	asParse.h \
	bPlusTree.h \
	base64.h \
	basicBed.h \
	bbiFile.h \
	bigBed.h \
	bigWig.h \
	binRange.h \
	bits.h \
	bwgInternal.h \
	cheapcgi.h \
	cirTree.h \
	common.h \
	dnaseq.h \
	dnautil.h \
	dystring.h \
	errabort.h \
	fuzzyFind.h \
	gfxPoly.h \
	hash.h \
	hmmstats.h \
	https.h \
	internet.h \
	linefile.h \
	localmem.h \
	memgfx.h \
	mime.h \
	net.h \
	obscure.h \
	options.h \
	pipeline.h \
	portable.h \
	psl.h \
	rangeTree.h \
	rbTree.h \
	sig.h \
	sqlList.h \
	sqlNum.h \
	udc.h \
	verbose.h \
	zlibFace.h

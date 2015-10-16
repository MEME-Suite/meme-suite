/********************************************************************
 * FILE: xlate-in.h
 * AUTHOR: James Johnson
 * CREATE DATE: 
 * DESCRIPTION: Create the structure for translating one alphabet into another.
 ********************************************************************/
#ifndef XLATE_IN_H
#define XLATE_IN_H

#include "alphabet.h"

typedef struct xlate_reader XLATE_READER_T;

XLATE_READER_T* xlate_reader_create(ALPH_T *src, ALPH_T *dest);

void xlate_reader_destroy(XLATE_READER_T* reader);

void xlate_reader_add(XLATE_READER_T* reader, const char *source, const char *dest);

void xlate_reader_done(XLATE_READER_T* reader);

XLATE_T* xlate_reader_translator(XLATE_READER_T* reader);

#endif

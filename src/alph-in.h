#ifndef ALPH_IN_H
#define ALPH_IN_H

#include <stdbool.h>
#include <stdint.h>

#include "parser-message.h"

typedef struct alph_reader ALPH_READER_T;

// this is a placeholder
// it will eventually be defined in alphabet.h when we're ready to make the switch
typedef struct {
  // as this structure is shared widely it uses reference counting
  // to manage the memory rather than making copies.
  uint64_t references;
  // the human readable name of the alphabet (ie DNA, Protein or something else)
  // if not provided then it will be set to the list of core symbols
  char* alph_name;
  // the number of core symbols (which start at index 1)
  int ncore;
  // the full number of symbols (core + ambiguous which start at index 1)
  int nfull;
  // all the symbols where index 0 is a special error placeholder
  // this is intended to allow the inner loop to avoid branching
  char* symbols;
  // the names for all the symbols (starting at index 1, 0 is reserved for error state)
  char** names;
  // the colours for all the symbols in the first 24 bits
  // red = bits 17-24, green = bits 9-16, blue = bits 1-8, unassigned = bits 25-32
  uint32_t* colours;
  // the number of comprising symbols, for core symbols this is 1
  uint8_t* ncomprise;
  // Zero terminated list of core symbols for each symbol (including core symbols)
  uint8_t** comprise;
  // The complements of core symbols only. Ambiguous symbols and core symbols
  // without complements will return 0.
  uint8_t* complement;
  // The index of the wildcard entry or 0 if there is no wildcard.
  // If there are multiple wildcards then this is the one first in the alphabet.
  uint8_t wildcard;
  // Encode a unsigned char to the index in the symbol array where the first index is an error state.
  // If a character is not a symbol then it will encode to 0.
  uint8_t encode[UCHAR_MAX + 1];
  // Encode a unsigned char to the index of the core symbol. Ambiguous symbols
  // with only one equal value will encode to their equal core symbol.
  // If a charater is not a core symbol/alias then it will encode to 0.
  uint8_t encode2core[UCHAR_MAX + 1];
} ALPH_T;

/*
 * alph_reader_create
 * Initialize the ALPH_READER_T
 */
ALPH_READER_T* alph_reader_create();

/*
 * alph_reader_destroy
 * Destroy the ALPH_READER_T
 */
void alph_reader_destroy(ALPH_READER_T *reader);

/*
 * alph_reader_header
 * Adds the header bypassing the text processing.
 */
void alph_reader_header(ALPH_READER_T *reader, int version, const char *name);

/*
 * alph_reader_core
 * Adds a core symbol bypassing the text processing.
 */
void alph_reader_core(ALPH_READER_T *reader, char symbol, const char* name, int colour, char complement);

/*
 * alph_reader_ambig
 * Adds a ambiguous symbol bypassing the text processing.
 */
void alph_reader_ambig(ALPH_READER_T *reader, char symbol, const char* name, int colour, const char *comprise);

/*
 * alph_reader_done
 * Finalize the input.
 */
void alph_reader_done(ALPH_READER_T *reader);

/*
 * alph_reader_update
 * Update the reader with a chunk of text.
 */
void alph_reader_update(ALPH_READER_T *reader, const char *chunk, size_t size, bool end);

/*
 * alph_reader_had_warning
 * Return true if an input caused a recoverable warning.
 */
bool alph_reader_had_warning(ALPH_READER_T *reader);

/*
 * alph_reader_had_error
 * Return true if an input caused an unrecoverable error.
 */
bool alph_reader_had_error(ALPH_READER_T *reader);

/*
 * alph_reader_has_message
 * Check if there are any pending warning or error mesages.
 */
bool alph_reader_has_message(ALPH_READER_T *reader);

/*
 * alph_reader_next_message
 * Return the next pending warning or error message.
 * The caller is responsible for freeing memory.
 */
PARMSG_T* alph_reader_next_message(ALPH_READER_T *reader);

/*
 * alph_reader_alphabet
 * Get the loaded alphabet.
 * This will return NULL if the parser is not done or there are errors.
 */
ALPH_T* alph_reader_alphabet(ALPH_READER_T *reader);

#endif

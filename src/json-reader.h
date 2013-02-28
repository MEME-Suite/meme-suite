/**************************************************************************
 * FILE: json-reader.h
 * AUTHOR: James Johnson 
 * CREATE DATE: 26 February 2012
 * PROJECT: shared
 * COPYRIGHT: UQ, 2012
 * VERSION: $Revision: 1.0 $
 * DESCRIPTION: Provides a interface for parsing JSON data out of a HTML file
 * provided that the data has been landmarked with "@JSON_VAR "
 **************************************************************************/

#ifndef JSON_READER_H
#define JSON_READER_H

#include <stdarg.h>
#include <stdbool.h>
#include <stddef.h>

typedef struct json_reader JSONRD_T;

typedef struct json_reader_callbacks JSONRD_CALLBACKS_T;
struct json_reader_callbacks {
  void (*error)(void *, char *, va_list);
  void (*start_data)(void *, char *, int); // data-name, strlen(data-name)
  void (*end_data)(void *);
  void (*property)(void *, char *, int); // property-name, strlen(property-name)
  void (*start_object)(void *);
  void (*end_object)(void *);
  void (*start_list)(void *);
  void (*end_list)(void *);
  void (*atom_null)(void *);
  void (*atom_bool)(void *, bool); // boolean
  void (*atom_number)(void *, long double); // number
  void (*atom_string)(void *, char *, int); // string, strlen(string)
};


/*
 * jsonrd_create
 * Creates a JSON parser that can extract data sections marked with the
 * landmark @JSON_VAR
 */
JSONRD_T* jsonrd_create(JSONRD_CALLBACKS_T *callbacks, void *user_data);

/*
 * jsonrd_destroy
 * Destroys a JSONRD_T
 */
void jsonrd_destroy(JSONRD_T *ctxt);

/*
 * jsonrd_update
 * Process a chunk of data with the JSON reader.
 */
void jsonrd_update(JSONRD_T *ctxt, const char *chunk, size_t size, bool end);

#endif


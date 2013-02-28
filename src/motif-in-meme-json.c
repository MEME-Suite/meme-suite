

#include "json-reader.h"
#include "linked-list.h"
#include "motif-in-meme-json.h"
#include "string-builder.h"


struct fscope {
  int options_found;
  int options_returned;
  int vmajor;
  int vminor;
  int vpatch;
  int strands;
  char *release;
  ARRAY_T *background;
  ARRAYLST_T *scanned_sites;
};

struct mscope {
  int options_found;
  int options_returned;
};

typedef struct path PATH_T;
struct path {
  char *property;
  int index;
};

typedef struct meme_data DATA_T;
struct meme_data {
  int options;
  struct fscope fscope;
  struct mscope mscope;
  int format_match;
  LINKLST_T *errors;
  LINKLST_T *path;
  STR_T *property;
  int index;
};
typedef struct mhtml2 MHTML2_T;
struct mhtml2 {
  JSONRD_T *jsonrd;
  DATA_T *data;
};

enum rules {
  VERSION, // string in the form of 3 dot separated numbers, only the first is required, when numbers are not given they're assumed to be zero
  DATE, // string in the form of a date and time
  BACKGROUND, // n-order background array (just the numbers), needs to know how many letters in the alphabet, in alphabetical order, eg. A C G T AA AC AG AT CA CC CG CT GA GC GG GT 
};

  /*
   * How would this work?
   *
   * Simple rule:
   * when version appears in the top object then call mhtml2_version passing
   * in string.
   *
   * When alphabet appears in the top object, then look for symbols property,
   * then when symbols is found then call mhtml2_alph_syms passing in string
   *
   * 
   */

/*
 *  Data
 *  string = Object
 *
 *  Object
 *  ordered set of Properties
 *
 *  Property:
 *  string = Value
 *
 *  List
 *  list of Values
 *
 *  Value
 *  null, bool, number, string, Object, List
 *
 * Important Properties?
 *    version, release, alphabet, alphabet>symbols, alphabet>freqs,
 *    motifs
 */

void path_add(DATA_T *data, char *property, int index) {
  PATH_T *path;
  path = mm_malloc(sizeof(PATH_T));
  if (property != NULL) {
    path->property = strdup(property);
  } else {
    path->property = NULL;
  }
  path->index = index;
  linklst_add(path, data->path);
}

void path_take(DATA_T *data) {
  if (linklst_size(data->path) > 0) {
    linklst_take(data->path);
  }
}

void json_error(void *user_data, char *format, va_list ap) {
  DATA_T *data;
  int len;
  char dummy[1], *msg;
  va_list ap_copy;
  data = (DATA_T*)user_data;
  va_copy(ap_copy, ap);
  len = vsnprintf(dummy, 1, format, ap_copy);
  va_end(ap_copy);
  msg = mm_malloc(sizeof(char) * (len + 1));
  vsnprintf(msg, len + 1, format, ap);
  linklst_add(msg, data->errors);
}
void json_start_data(void *user_data, char *section_name, int section_name_len) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "Start Data %s\n", section_name);
}
void json_end_data(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "End Data\n");
}
void json_property(void *user_data, char *property_name, int property_name_len) {
  DATA_T *data;
  data = (DATA_T*)user_data;
  str_set(data->property, property_name, property_name_len);

  if (strcmp(property_name, "version") == 0) {

  } else if (strcmp(property_name, "release") == 0) {

  }

  fprintf(stdout, "%s = ", property_name);
}
void json_start_object(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "{\n");
}
void json_end_object(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "}\n");
}
void json_start_list(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "[\n");
}
void json_end_list(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "]\n");
}
void json_null(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "null\n");
}
void json_bool(void *user_data, bool value) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "%s\n", (value ? "true" : "false"));
}
void json_number(void *user_data, long double value) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "%Lg\n", value);
}
void json_string(void *user_data, char *value, int value_len) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "%s\n", value);
}
/*****************************************************************************
 * Setup the callbacks
 ****************************************************************************/
static JSONRD_CALLBACKS_T* setup_callbacks(JSONRD_CALLBACKS_T *callbacks) {
  callbacks->error = json_error;
  callbacks->start_data = json_start_data;
  callbacks->end_data = json_end_data;
  callbacks->property = json_property;
  callbacks->start_object = json_start_object;
  callbacks->end_object = json_end_object;
  callbacks->start_list = json_start_list;
  callbacks->end_list = json_end_list;
  callbacks->atom_null = json_null;
  callbacks->atom_bool = json_bool;
  callbacks->atom_number = json_number;
  callbacks->atom_string = json_string;
  return callbacks;
}

/*****************************************************************************
 * Create the parser data structure
 ****************************************************************************/
static DATA_T* create_parser_data(int options, const char *optional_filename) {
  DATA_T *data;
  data = mm_malloc(sizeof(DATA_T));
  memset(data, 0, sizeof(DATA_T));
  data->options = options;
  data->format_match = file_name_match("meme", "html", optional_filename);
  data->errors= linklst_create();
  data->path = linklst_create();
  return data;
}
/*****************************************************************************
 * Destroy the parser data structure
 ****************************************************************************/
static void destroy_parser_data(DATA_T *data) {
  linklst_destroy_all(data->errors, free);
  memset(data, 0, sizeof(DATA_T));
  free(data);
}

/*****************************************************************************
 * Create the parser for MEME HTML with JSON data
 ****************************************************************************/
void* mhtml2_create(const char *optional_filename, int options) {
  JSONRD_CALLBACKS_T callbacks;
  MHTML2_T *parser;
  parser = mm_malloc(sizeof(MHTML2_T));
  memset(parser, 0, sizeof(MHTML2_T));
  parser->data = create_parser_data(options, optional_filename);
  parser->jsonrd = jsonrd_create(setup_callbacks(&callbacks), parser->data);
  return parser;
}

/*****************************************************************************
 * Destroy the parser
 ****************************************************************************/
void mhtml2_destroy(void *data) {
  MHTML2_T *parser;
  parser = (MHTML2_T*)data;
  jsonrd_destroy(parser->jsonrd);
  destroy_parser_data(parser->data);
  memset(parser, 0, sizeof(MHTML2_T));
  free(parser);
}

/*****************************************************************************
 * Update the parser
 ****************************************************************************/
void mhtml2_update(void *data, const char *chunk, size_t size, short end) {
  MHTML2_T *parser;
  parser = (MHTML2_T*)data;
  jsonrd_update(parser->jsonrd, chunk, size, end != 0);
}

/*****************************************************************************
 * 
 ****************************************************************************/
short mhtml2_has_format_match(void *data) {
  MHTML2_T *parser;
  parser = (MHTML2_T*)data;
  return parser->data->format_match;
}

/*****************************************************************************
 * 
 ****************************************************************************/
short mhtml2_has_error(void *data) {
  MHTML2_T *parser;
  parser = (MHTML2_T*)data;
  return linklst_size(parser->data->errors) > 0;
}

/*****************************************************************************
 * 
 ****************************************************************************/
char* mhtml2_next_error(void *data) {
  MHTML2_T *parser;
  parser = (MHTML2_T*)data;
  return linklst_pop(parser->data->errors);
}

/*****************************************************************************
 * 
 ****************************************************************************/
short mhtml2_has_motif(void *data) {
  return false;
}

/*****************************************************************************
 * 
 ****************************************************************************/
MOTIF_T* mhtml2_next_motif(void *data) {
  return NULL;
}

/*****************************************************************************
 * 
 ****************************************************************************/
ALPH_T mhtml2_get_alphabet(void *data) {
  return DNA_ALPH;
}

/*****************************************************************************
 * 
 ****************************************************************************/
int mhtml2_get_strands(void *data) {
  return 2;
}

/*****************************************************************************
 * 
 ****************************************************************************/
BOOLEAN_T mhtml2_get_bg(void *data, ARRAY_T **bg) {
  return false;
}

/*****************************************************************************
 * 
 ****************************************************************************/
void* mhtml2_motif_optional(void *data, int option) {
  MHTML2_T *parser;
  parser = (MHTML2_T*)data;
  if (!(parser->data->options & option)) {
    die("Requested value of optional component which was not requested "
        "during construction.\n");
    return NULL;
  }
  //TODO
  return NULL;
}

/*****************************************************************************
 * 
 ****************************************************************************/
void* mhtml2_file_optional(void *data, int option) {
  MHTML2_T *parser;
  parser = (MHTML2_T*)data;
  if (!(parser->data->options & option)) {
    die("Requested value of optional component which was not requested "
        "during construction.\n");
    return NULL;
  }
  if (parser->data->fscope.options_found & option) {
    if (parser->data->fscope.options_returned & option) {
      die("Sorry, optional values are only returned once. "
          "This is because we can not guarantee that the "
          "previous caller did not deallocate the memory. "
          "Hence this is a feature to avoid memory bugs.\n");
      return NULL;
    }
    parser->data->fscope.options_returned |= option;
  } else {
    // Not yet found or unsupported
    return NULL;
  }
  switch (option) {
    case SCANNED_SITES:
      return parser->data->fscope.scanned_sites;
    default:
      die("Option code %d does not match any single option. "
          "This means that it must contain multiple options "
          "and only one is allowed at a time\n.", option);
  }
  return NULL; //unreachable! make compiler happy
}



#include "json-checker.h"
#include "linked-list.h"
#include "motif-in-meme-json.h"
#include "motif-spec.h"
#include "string-builder.h"


struct fscope {
  int options_found;
  int options_returned;
  int version[3];
  int strands;
  char *release;
  ALPH_T alphabet;
  ARRAY_T *background;
  ARRAYLST_T *scanned_sites;
};

struct mscope {
  int options_found;
  int options_returned;
  MOTIF_T *motif;
};

typedef struct meme_data DATA_T;
struct meme_data {
  int options;
  struct fscope fscope;
  int format_match;
  LINKLST_T *errors;
  LINKLST_T *motifs;
  STR_T *property;
  int index;
};

typedef struct mhtml2 MHTML2_T;
struct mhtml2 {
  JSONCHK_T *reader;
  DATA_T *data;
};

/*****************************************************************************
 * An error occurred parsing the MEME HTML+JSON file
 ****************************************************************************/
void mhtml2_verror(void *user_data, char *format, va_list ap) {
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

static void error(void *user_data, char *format, ...) {
  va_list ap;
  va_start(ap, format);
  mhtml2_verror(user_data, format, ap);
  va_end(ap);
}

/*****************************************************************************
 * callbacks
 ****************************************************************************/
bool mhtml2_version(void *user_data, void *owner, const char *property, const char *value, size_t value_len) {
  DATA_T* data;
  int i;
  char *start, *end;
  data = (DATA_T*)owner;
  for (i = 0, start = (char*)value; i < 3; i++) {
    data->fscope.version[i] = strtol(start, &end, 10);
    if (start == end || !(*end == '\0' || *end == '.')) {
      error(data, "The version string is incorrectly formatted.");
      return false;
    }
    if (*end == '\0') break;
    start = end+1;
  }
  for (i++; i < 3; i++) data->fscope.version[i] = 0;
  fprintf(stdout, "VERSION: %d-%d-%d\n", data->fscope.version[0], 
      data->fscope.version[1], data->fscope.version[2]);
  return true;
}

bool mhtml2_release(void *user_data, void *owner, const char *property, const char *value, size_t value_len) {
  DATA_T *data;
  data = (DATA_T*)owner;
  data->fscope.release = strdup(value);
  fprintf(stdout, "RELEASE: %s\n", data->fscope.release);
  return true;
}

bool mhtml2_alph_symbols(void *user_data, void *owner, const char *property, const char *value, size_t value_len) {
  DATA_T* data;
  data = (DATA_T*)owner;
  data->fscope.alphabet = alph_type(value, value_len);
  fprintf(stdout, "ALPHABET: %s\n", alph_name(data->fscope.alphabet));
  return true;
}

bool mhtml2_freqs(void *user_data, void *owner, const char *property, void *value) {
  DATA_T* data;
  data = (DATA_T*)owner;
  data->fscope.background = (ARRAY_T*)value;
  fprintf(stdout, "BACKGROUND: ");
  print_array(data->fscope.background, 8, 6, true, stdout);
  return true;
}

void* mhtml2_freqs_create(void *user_data, void *owner) {
  DATA_T* data;
  data = (DATA_T*)owner;
  switch (data->fscope.alphabet) {
    case DNA_ALPH:
    case PROTEIN_ALPH:
      return allocate_array(alph_size(data->fscope.alphabet, ALPH_SIZE));
    default:
      error(data, "The alphabet should be listed in the file before any frequencies");
      return NULL;
  }
}

void* mhtml2_freqs_finalize(void *user_data, void *owner, void *value) {
  DATA_T* data;
  ARRAY_T* freqs;
  long double sum, delta;
  data = (DATA_T*)owner;
  freqs = (ARRAY_T*)value;
  sum = array_total(freqs);
  delta = sum - 1.0;
  if (delta < 0) delta = -delta;
  if (delta > 0.01) {
    error(data, "The frequencies do not sum to 1.");
    return NULL;
  }
  return freqs;
}

void mhtml2_freqs_abort(void *value) {
  free_array((ARRAY_T*)value);
}

bool mhtml2_freqs_set(void *user_data, void *list, int index, long double value) {
  DATA_T *data;
  ARRAY_T *freqs;
  freqs = (ARRAY_T*)list;
  if (index >= get_array_length(freqs)) {
    data = (DATA_T*)user_data;
    error(data, "Too many frequencies for the alphabet.");
    return false;
  }
  set_array_item(index, value, freqs);
  return true;
}


bool mhtml2_motif_set(void *user_data, void *owner, int index, void *value) {
  DATA_T* data;
  data = (DATA_T*)owner;
  linklst_add(value, data->motifs);
  return true;
}

void* mhtml2_motif_create(void *user_data, void *owner) {
  struct mscope *motif_data;
  motif_data = mm_malloc(sizeof(struct mscope));
  memset(motif_data, 0, sizeof(struct mscope));
  motif_data->options_found = 0;
  motif_data->options_returned = 0;
  motif_data->motif = mm_malloc(sizeof(MOTIF_T));
  memset(motif_data, 0, sizeof(MOTIF_T));
  return motif_data;
}

void* mhtml2_motif_finalize(void *user_data, void *owner, void *value) {
  return value;
}

void mhtml2_motif_abort(void *value) {
  struct mscope *motif_data;
  motif_data = (struct mscope*)value;
  destroy_motif(motif_data->motif);
  free(motif_data);
}

bool mhtml2_motif_id(void *user_data, void *owner, const char *property, const char *value, size_t value_len) {
  struct mscope *motif_data;
  motif_data = (struct mscope*)owner;
  set_motif_id(value, value_len, motif_data->motif);
  set_motif_strand('+', motif_data->motif);
  return true;
}

bool mhtml2_motif_alt(void *user_data, void *owner, const char *property, const char *value, size_t value_len) {
  struct mscope *motif_data;
  motif_data = (struct mscope*)owner;
  set_motif_id2(value, value_len, motif_data->motif);
  return true;
}

bool mhtml2_motif_evalue(void *user_data, void *owner, const char *property, const char *value, size_t value_len) {
  struct mscope *motif_data;
  motif_data = (struct mscope*)owner;
  motif_data->motif->log_evalue = log10_evalue_from_string(value);
  motif_data->motif->evalue = exp10(motif_data->motif->log_evalue);
  return true;
}

bool mhtml2_motif_len(void *user_data, void *owner, const char *property, long double value) {
  DATA_T *data;
  struct mscope *motif_data;
  motif_data = (struct mscope*)owner;
  motif_data->motif->length = (int)value;
  // check for non-integers
  if (value != motif_data->motif->length) {
    data = (DATA_T*)user_data;
    error(data, "Expected integer for motif length.");
    return false;
  }
  return true;
}

bool mhtml2_motif_nsites(void *user_data, void *owner, const char *property, long double value) {
  struct mscope *motif_data;
  motif_data = (struct mscope*)owner;
  motif_data->motif->num_sites = (double)value;
  return true;
}

bool mhtml2_motif_ic(void *user_data, void *owner, const char *property, long double value) {
  struct mscope *motif_data;
  motif_data = (struct mscope*)owner;
  motif_data->motif->complexity = (double)value;
  return true;
}

/*****************************************************************************
 * Define the structure of the JSON document
 ****************************************************************************/
JSON_OBJ_DEF_T *json_def() {
  return 
    jd_obj(NULL, NULL, NULL, true, 8,
      jd_pstr("version", true, mhtml2_version),
      jd_pstr("release", true, mhtml2_release),
      jd_plst("cmd", true, NULL, 
        jd_lstr(NULL, NULL, NULL, NULL)
      ),
      jd_pobj("options", true, NULL, 
        jd_obj(NULL, NULL, NULL, true, 2,
          jd_pstr("distribution", true, NULL),
          jd_pobj("stop_conditions", true, NULL,
            jd_obj(NULL, NULL, NULL, false, 1,
              jd_pnum("count", false, NULL)
            )
          )
        )
      ),
      jd_pobj("alphabet", true, NULL,
        jd_obj(NULL, NULL, NULL, false, 2,
          jd_pstr("symbols", true, mhtml2_alph_symbols),
          jd_plst("freqs", true, mhtml2_freqs,
            jd_lnum(mhtml2_freqs_create, mhtml2_freqs_finalize, mhtml2_freqs_abort, mhtml2_freqs_set)
          )
        )
      ),
      jd_pobj("sequence_db", true, NULL,
        jd_obj(NULL, NULL, NULL, false, 3,
          jd_pstr("source", true, NULL),
          jd_plst("freqs", true, NULL,
            jd_lnum(NULL, NULL, NULL, NULL)
          ),
          jd_plst("sequences", true, NULL,
            jd_lobj(NULL, NULL, NULL, NULL,
              jd_obj(NULL, NULL, NULL, false, 3,
                jd_pstr("name", true, NULL),
                jd_pnum("length", true, NULL),
                jd_pnum("weight", true, NULL)
              )
            )
          )
        )
      ),  
      jd_plst("motifs", true, NULL,
        jd_lobj(NULL, NULL, NULL, mhtml2_motif_set,
          jd_obj(mhtml2_motif_create, mhtml2_motif_finalize, mhtml2_motif_abort, true, 14,
            jd_pnum("db", true, NULL),
            jd_pstr("id", true, mhtml2_motif_id),
            jd_pstr("alt", true, mhtml2_motif_alt),
            jd_pnum("len", true, mhtml2_motif_len),
            jd_pnum("nsites", true, mhtml2_motif_nsites),
            jd_pstr("evalue", true, mhtml2_motif_evalue),
            jd_pnum("ic", true, mhtml2_motif_ic),
            jd_pnum("re", true, NULL),
            jd_pnum("llr", true, NULL),
            jd_pnum("bt", true, NULL),
            jd_pnum("time", true, NULL),
            jd_plst("psm", true, NULL,
              jd_llst(NULL, NULL, NULL, NULL,
                jd_lnum(NULL, NULL, NULL, NULL)
              )
            ),
            jd_plst("pwm", true, NULL,
              jd_llst(NULL, NULL, NULL, NULL,
                jd_lnum(NULL, NULL, NULL, NULL)
              )
            ),
            jd_plst("sites", true, NULL,
              jd_lobj(NULL, NULL, NULL, NULL,
                jd_obj(NULL, NULL, NULL, false, 7,
                  jd_pnum("seq", true, NULL),
                  jd_pnum("pos", true, NULL),
                  jd_pbool("rc", true, NULL),
                  jd_pnum("pvalue", true, NULL),
                  jd_pstr("lflank", true, NULL),
                  jd_pstr("match", true, NULL),
                  jd_pstr("rflank", true, NULL)
                )
              )
            )
          )
        )
      ),
      jd_plst("scan", true, NULL,
        jd_lobj(NULL, NULL, NULL, NULL,
          jd_obj(NULL, NULL, NULL, true, 3,
            jd_pnum("seq", true, NULL),
            jd_pnum("pvalue", true, NULL),
            jd_plst("sites", true, NULL,
              jd_lobj(NULL, NULL, NULL, NULL,
                jd_obj(NULL, NULL, NULL, true, 4,
                  jd_pnum("motif", true, NULL),
                  jd_pnum("pos", true, NULL),
                  jd_pbool("rc", true, NULL),
                  jd_pnum("pvalue", true, NULL)
                )
              )
            )
          )
        )
      )
    );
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
  MHTML2_T *parser;
  parser = mm_malloc(sizeof(MHTML2_T));
  memset(parser, 0, sizeof(MHTML2_T));
  parser->data = create_parser_data(options, optional_filename);
  parser->reader = jsonchk_create(mhtml2_verror, parser->data, json_def());
  return parser;
}

/*****************************************************************************
 * Destroy the parser
 ****************************************************************************/
void mhtml2_destroy(void *data) {
  MHTML2_T *parser;
  parser = (MHTML2_T*)data;
  jsonchk_destroy(parser->reader);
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
  jsonchk_update(parser->reader, chunk, size, end != 0);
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

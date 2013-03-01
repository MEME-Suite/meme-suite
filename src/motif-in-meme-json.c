

#include "json-reader.h"
#include "linked-list.h"
#include "motif-in-meme-json.h"
#include "string-builder.h"

#define ALLOW_NULL 1
#define ALLOW_BOOL 2
#define ALLOW_NUMBER 4
#define ALLOW_STRING 8
#define ALLOW_OBJECT 16
#define ALLOW_LIST 32

typedef struct json_obj_def JSON_OBJ_DEF_T;
typedef struct json_lst_def JSON_LST_DEF_T;
typedef struct json_prop_def JSON_PROP_DEF_T;

struct json_obj_def {
  // initilize whatever datastructure is needed by the object, return the
  // struct that will be passed into property functions
  void* (*setup)(void *owner);
  // called just before returning the object to the owner
  void* (*finalize)(void *owner, void *object);
  // lookup for properties
  RBTREE_T *properties;
  // should unknown properties be ignored or cause an error?
  bool ignore_unknown;
};

struct json_lst_def {
  // bitset of allowed list types, if you're sane this will only be one type,
  // maybe including null
  int allowed_types;
  // initilise whatever datastructure is need by the list, return the object
  // to be passed into list item functions
  void* (*setup)(void *owner);
  // finish with the list and get it ready to return to the owner
  // return the object to be passed to the owner
  void* (*finalize)(void *owner, void *list);
  // actions to take depending on the type of the item:
  void (*item_null)(void* list, int index);
  void (*item_bool)(void* list, int index, bool value);
  void (*item_number)(void* list, int index, double long value);
  void (*item_string)(void* list, int index, char* value, size_t value_len);
  void (*item_list)(void* list, int index, void* value);
  void (*item_object)(void* list, int index, void* value);
  // defines the structure of a child object, or null
  JSON_OBJ_DEF_T *child_obj;
  // defines the structure of a child list or null
  JSON_LST_DEF_T *child_lst;
};

struct json_prop_def {
  char *name;
  // bitset of allowed property types, if you're sane this will only be one type,
  // maybe including null
  int allowed_types;
  // actions to take depending on the type of the property, or null
  void (*prop_null)(void* object);
  void (*prop_bool)(void* object, bool value);
  void (*prop_number)(void* object, double long value);
  void (*prop_string)(void* object, char* value, size_t value_len);
  void (*prop_list)(void* object, void* value);
  void (*prop_object)(void* object, void* value);
  // defines the structure of a child object, or null
  JSON_OBJ_DEF_T *child_obj;
  // defines the structure of a child list or null
  JSON_LST_DEF_T *child_lst;
};

void jd_obj_destroy(void *obj) {
  JSON_OBJ_DEF_T *o;
  o = (JSON_OBJ_DEF_T*)obj;
  rbtree_destroy(o->properties);
  memset(o, 0, sizeof(JSON_OBJ_DEF_T));
  free(o);
}

void jd_lst_destroy(void *lst) {
  JSON_LST_DEF_T *l;
  l = (JSON_LST_DEF_T*)lst;
  if (l->child_obj != NULL) jd_obj_destroy(l->child_obj);
  if (l->child_lst != NULL) jd_lst_destroy(l->child_lst);
  memset(l, 0, sizeof(JSON_LST_DEF_T));
  free(l);
}

void jd_prop_destroy(void *prop) {
  JSON_PROP_DEF_T *p;
  p = (JSON_PROP_DEF_T*)prop;
  if (p->child_obj != NULL) jd_obj_destroy(p->child_obj);
  if (p->child_lst != NULL) jd_lst_destroy(p->child_lst);
  memset(p, 0, sizeof(JSON_PROP_DEF_T));
  free(p);
}

JSON_OBJ_DEF_T* jd_obj(void* (*setup)(void *), 
    void* (*finalize)(void *, void *), bool ignore_unknown,
    int property_count, ...) {
  JSON_OBJ_DEF_T *obj_def;
  JSON_PROP_DEF_T *prop_def;
  va_list ap;
  int i;
  obj_def = mm_malloc(sizeof(JSON_OBJ_DEF_T));
  memset(obj_def, 0, sizeof(JSON_OBJ_DEF_T));
  obj_def->setup = setup;
  obj_def->finalize = finalize;
  obj_def->ignore_unknown = ignore_unknown;
  obj_def->properties = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, jd_prop_destroy);
  va_start(ap, property_count);
  for (i = 0; i < property_count; i++) {
    prop_def = va_arg(ap, JSON_PROP_DEF_T*);
    rbtree_put(obj_def->properties, prop_def->name, prop_def);
  }
  va_end(ap);
  return obj_def;
}

JSON_PROP_DEF_T* jd_pbool(char *name, void (*prop_bool)(void*, bool)) {
  JSON_PROP_DEF_T *prop;
  prop = mm_malloc(sizeof(JSON_PROP_DEF_T));
  memset(prop, 0, sizeof(JSON_PROP_DEF_T));
  prop->name = name;
  prop->allowed_types = ALLOW_BOOL;
  prop->prop_bool = prop_bool;
  return prop;
}

JSON_PROP_DEF_T* jd_pnum(char *name, void (*prop_number)(void*, double long)) {
  JSON_PROP_DEF_T *prop;
  prop = mm_malloc(sizeof(JSON_PROP_DEF_T));
  memset(prop, 0, sizeof(JSON_PROP_DEF_T));
  prop->name = name;
  prop->allowed_types = ALLOW_NUMBER;
  prop->prop_number = prop_number;
  return prop;
}

JSON_PROP_DEF_T* jd_pstr(char *name, void (*prop_string)(void*, char*, size_t)) {
  JSON_PROP_DEF_T *prop;
  prop = mm_malloc(sizeof(JSON_PROP_DEF_T));
  memset(prop, 0, sizeof(JSON_PROP_DEF_T));
  prop->name = name;
  prop->allowed_types = ALLOW_STRING;
  prop->prop_string = prop_string;
  return prop;
}

JSON_PROP_DEF_T* jd_plst(char *name, void (*prop_list)(void*, void*), JSON_LST_DEF_T *lst_def) {
  JSON_PROP_DEF_T *prop;
  prop = mm_malloc(sizeof(JSON_PROP_DEF_T));
  memset(prop, 0, sizeof(JSON_PROP_DEF_T));
  prop->name = name;
  prop->allowed_types = ALLOW_LIST;
  prop->prop_list = prop_list;
  prop->child_lst = lst_def;
  return prop;
}

JSON_PROP_DEF_T* jd_pobj(char *name, void (*prop_object)(void*, void*), JSON_OBJ_DEF_T *obj_def) {
  JSON_PROP_DEF_T *prop;
  prop = mm_malloc(sizeof(JSON_PROP_DEF_T));
  memset(prop, 0, sizeof(JSON_PROP_DEF_T));
  prop->name = name;
  prop->allowed_types = ALLOW_OBJECT;
  prop->prop_object = prop_object;
  prop->child_obj = obj_def;
  return prop;
}

JSON_LST_DEF_T* jd_lnum(void* (*setup)(void*), void* (*finalize)(void*, void*),
    void (*item_number)(void*, int, double long)) {
  JSON_LST_DEF_T *lst;
  lst = mm_malloc(sizeof(JSON_LST_DEF_T));
  memset(lst, 0, sizeof(JSON_LST_DEF_T));
  lst->setup = setup;
  lst->finalize = finalize;
  lst->allowed_types = ALLOW_NUMBER;
  lst->item_number = item_number;
  return lst;
}

JSON_LST_DEF_T* jd_lstr(void* (*setup)(void*), void* (*finalize)(void*, void*),
    void (*item_string)(void*, int, char*, size_t)) {
  JSON_LST_DEF_T *lst;
  lst = mm_malloc(sizeof(JSON_LST_DEF_T));
  memset(lst, 0, sizeof(JSON_LST_DEF_T));
  lst->setup = setup;
  lst->finalize = finalize;
  lst->allowed_types = ALLOW_STRING;
  lst->item_string = item_string;
  return lst;
}

JSON_LST_DEF_T* jd_llst(void* (*setup)(void*), void* (*finalize)(void*, void*),
    void (*item_list)(void*, int, void*), JSON_LST_DEF_T *lst_def) {
  JSON_LST_DEF_T *lst;
  lst = mm_malloc(sizeof(JSON_LST_DEF_T));
  memset(lst, 0, sizeof(JSON_LST_DEF_T));
  lst->setup = setup;
  lst->finalize = finalize;
  lst->allowed_types = ALLOW_LIST;
  lst->item_list = item_list;
  lst->child_lst = lst_def;
  return lst;
}

JSON_LST_DEF_T* jd_lobj(void* (*setup)(void*), void* (*finalize)(void*, void*),
    void (*item_object)(void*, int, void*), JSON_OBJ_DEF_T *obj_def) {
  JSON_LST_DEF_T *lst;
  lst = mm_malloc(sizeof(JSON_LST_DEF_T));
  memset(lst, 0, sizeof(JSON_LST_DEF_T));
  lst->setup = setup;
  lst->finalize = finalize;
  lst->allowed_types = ALLOW_OBJECT;
  lst->item_object = item_object;
  lst->child_obj = obj_def;
  return lst;
}

/*****************************************************************************
 * Define the structure of the JSON document
 ****************************************************************************/
JSON_OBJ_DEF_T *json_def() {
  return 
    jd_obj(NULL, NULL, true, 8,
      jd_pstr("version", NULL),
      jd_pstr("release", NULL),
      jd_plst("cmd", NULL, 
        jd_lstr(NULL, NULL, NULL)
      ),
      jd_pobj("options", NULL, 
        jd_obj(NULL, NULL, true, 2,
          jd_pstr("distribution", NULL),
          jd_pobj("stop_conditions", NULL,
            jd_obj(NULL, NULL, false, 1,
              jd_pnum("count", NULL)
            )
          )
        )
      ),
      jd_pobj("alphabet", NULL,
        jd_obj(NULL, NULL, false, 2,
          jd_pstr("symbols", NULL),
          jd_plst("freqs", NULL,
            jd_lnum(NULL, NULL, NULL)
          )
        )
      ),
      jd_pobj("sequence_db", NULL,
        jd_obj(NULL, NULL, false, 3,
          jd_pstr("source", NULL),
          jd_plst("freqs", NULL,
            jd_lnum(NULL, NULL, NULL)
          ),
          jd_plst("sequences", NULL,
            jd_lobj(NULL, NULL, NULL,
              jd_obj(NULL, NULL, false, 3,
                jd_pstr("name", NULL),
                jd_pnum("length", NULL),
                jd_pnum("weight", NULL)
              )
            )
          )
        )
      ),  
      jd_plst("motifs", NULL,
        jd_lobj(NULL, NULL, NULL,
          jd_obj(NULL, NULL, true, 14,
            jd_pnum("db", NULL),
            jd_pstr("id", NULL),
            jd_pstr("alt", NULL),
            jd_pnum("len", NULL),
            jd_pnum("nsites", NULL),
            jd_pstr("evalue", NULL),
            jd_pnum("ic", NULL),
            jd_pnum("re", NULL),
            jd_pnum("llr", NULL),
            jd_pnum("bt", NULL),
            jd_pnum("time", NULL),
            jd_plst("psm", NULL,
              jd_llst(NULL, NULL, NULL,
                jd_lnum(NULL, NULL, NULL)
              )
            ),
            jd_plst("pwm", NULL,
              jd_llst(NULL, NULL, NULL,
                jd_lnum(NULL, NULL, NULL)
              )
            ),
            jd_plst("sites", NULL,
              jd_lobj(NULL, NULL, NULL,
                jd_obj(NULL, NULL, false, 7,
                  jd_pnum("seq", NULL),
                  jd_pnum("pos", NULL),
                  jd_pbool("rc", NULL),
                  jd_pnum("pvalue", NULL),
                  jd_pstr("lflank", NULL),
                  jd_pstr("match", NULL),
                  jd_pstr("rflank", NULL)
                )
              )
            )
          )
        )
      ),
      jd_plst("scan", NULL,
        jd_lobj(NULL, NULL, NULL,
          jd_obj(NULL, NULL, true, 3,
            jd_pstr("seq", NULL),
            jd_pnum("pvalue", NULL),
            jd_plst("sites", NULL,
              jd_lobj(NULL, NULL, NULL,
                jd_obj(NULL, NULL, true, 4,
                  jd_pnum("motif", NULL),
                  jd_pnum("pos", NULL),
                  jd_pbool("rc", NULL),
                  jd_pnum("pvalue", NULL)
                )
              )
            )
          )
        )
      )
    );
}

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

typedef struct meme_data DATA_T;
struct meme_data {
  int options;
  struct fscope fscope;
  struct mscope mscope;
  int format_match;
  LINKLST_T *errors;
  STR_T *property;
  int index;
};

typedef struct mhtml2 MHTML2_T;
struct mhtml2 {
  JSONRD_T *jsonrd;
  DATA_T *data;
};

/*****************************************************************************
 * The JSON parser found a syntax error.
 ****************************************************************************/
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
/*****************************************************************************
 * The JSON parser found an annotated JSON section
 ****************************************************************************/
void json_start_data(void *user_data, char *section_name, int section_name_len) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "Start Data %s\n", section_name);
}
/*****************************************************************************
 * The JSON parser found the end of the annotated JSON section
 ****************************************************************************/
void json_end_data(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "End Data\n");
}
/*****************************************************************************
 * The JSON parser read a object property
 ****************************************************************************/
void json_property(void *user_data, char *property_name, int property_name_len) {
  DATA_T *data;
  data = (DATA_T*)user_data;
  str_set(data->property, property_name, property_name_len);

  if (strcmp(property_name, "version") == 0) {

  } else if (strcmp(property_name, "release") == 0) {

  }

  fprintf(stdout, "%s = ", property_name);
}
/*****************************************************************************
 * The JSON parser read the start of a object
 ****************************************************************************/
void json_start_object(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "{\n");
}
/*****************************************************************************
 * The JSON parser read the end of an object
 ****************************************************************************/
void json_end_object(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "}\n");
}
/*****************************************************************************
 * The JSON parser read the start of a list
 ****************************************************************************/
void json_start_list(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "[\n");
}
/*****************************************************************************
 * The JSON parser read the end of a list
 ****************************************************************************/
void json_end_list(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "]\n");
}
/*****************************************************************************
 * The JSON parser read a null value
 ****************************************************************************/
void json_null(void *user_data) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "null\n");
}
/*****************************************************************************
 * The JSON parser read a boolean value
 ****************************************************************************/
void json_bool(void *user_data, bool value) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "%s\n", (value ? "true" : "false"));
}
/*****************************************************************************
 * The JSON parser read a numeric value
 ****************************************************************************/
void json_number(void *user_data, long double value) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "%Lg\n", value);
}
/*****************************************************************************
 * The JSON parser read a string value
 ****************************************************************************/
void json_string(void *user_data, char *value, int value_len) {
  DATA_T *data;
  data = (DATA_T*)user_data;

  fprintf(stdout, "%s\n", value);
}
/*****************************************************************************
 * Setup the JSON parser callback functions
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

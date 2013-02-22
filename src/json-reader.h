

typedef struct json_reader JSONRD_T;

typedef struct json_reader_callbacks JSONRD_CALLBACKS_T;

struct json_reader_callbacks {
  void (*error)(void *, char *, va_list);
  void (*start_data)(void *, char *, int); // data-name, strlen(data-name)
  void (*end_data)(void *);
  void (*property)(void *, char *, int); // property-name, strlen(property-name)
  void (*start_object)(void *);
  void (*end_object)(void *);
  void (*start_array)(void *);
  void (*end_array)(void *);
  void (*atom_null)(void *);
  void (*atom_bool)(void *, int); // boolean
  void (*atom_number)(void *, long double); // number
  void (*atom_string)(void *, char *, int); // string, strlen(string)
};

/*
 * FILE: html-monolith.c
 * AUTHOR: James Johnson 
 * CREATE DATE: 30-November-2011
 * PROJECT: shared
 * COPYRIGHT: UQ, 2009
 * VERSION: $Revision: 1.0 $
 * DESCRIPTION: It's easier for the user to handle one html results file than 
 * a html file, a couple of javascript files and a couple of css files. However 
 * when developing it is easier to keep the files seperate. This provides the
 * tools to merge all the disparate resources into one file as well as easily
 * generate JSON data to subsitiute for an included script file at run time.
 */
#include <assert.h>
#include <errno.h>
#include <stdio.h>
#include <string.h>

#include "buffer.h"
#include "html-monolith.h"
#include "red-black-tree.h"
#include "regex-utils.h"
#include "utils.h"

struct monolith_writer {
  char* search_dir;
  FILE* src;
  FILE* dest;
  BOOLEAN_T autoclose;
  RBTREE_T* replace_json;
  JSONWR_T* json_writer;
  BUF_T* buffer;
  BMSTR_T* landmarks[2];
  regex_t source_re;
};

#define CHUNK 100

const char *SCRIPT_START = "<script src=\"";
const char *SCRIPT_END = "\"></script>";
const char *LINK_START = "<link rel=\"stylesheet\" type=\"text/css\" href=\"";
const char *LINK_END = "\">";

const char *SCRIPT_OPEN = "<script type=\"text/javascript\">";
const char *SCRIPT_CLOSE = "</script>";
const char *STYLE_OPEN = "<style type=\"text/css\">";
const char *STYLE_CLOSE = "</style>";

const char *SOURCE_PAT = "^[a-zA-Z_-]+\\.(js|css)$";

/*
 * Return true if the letter is a double quote
 */
static int is_quote(void *ignored, int letter) {
  return letter == '"';
}

/*
 * Echo the file to the dest
 */
static void echo_file(MLWR_T* mlwr, BOOLEAN_T is_style, char *secondary_source) {
  char buffer[CHUNK];
  size_t size_read;
  char *src_path;
  FILE *src_file;
  src_path = make_path_to_file(mlwr->search_dir, secondary_source);
  src_file = fopen(src_path, "r");
  if (src_file) {
    fprintf(mlwr->dest, "%s\n", (is_style ? STYLE_OPEN : SCRIPT_OPEN));
    while ((size_read = fread(buffer, sizeof(char), CHUNK, src_file)) != 0) {
      fwrite(buffer, sizeof(char), size_read, mlwr->dest);
    }
    fclose(src_file);
    fprintf(mlwr->dest, "\n    %s", (is_style ? STYLE_CLOSE : SCRIPT_CLOSE));
  } else {
    // can't find it, issue a warning
    fprintf(stderr, "Can not open included file \"%s\".\n", src_path);
  }
  free(src_path);
}

/*
 * mlwr_create
 * Creates a html monolith writer.
 * Takes the directory to search for sources, the name of the primary source.
 * Returns null if the primary source does not exist.
 */
MLWR_T* mlwr_create(const char* search_dir, const char* primary_source) {
  MLWR_T *mlwr;
  char *src_path;
  FILE *src_file;
  src_path = make_path_to_file(search_dir, primary_source);
  src_file = fopen(src_path, "r");
  free(src_path);
  if (!src_file) return NULL;
  mlwr = mm_malloc(sizeof(MLWR_T));
  memset(mlwr, 0, sizeof(MLWR_T));
  mlwr->search_dir = strdup(search_dir);
  mlwr->src = src_file;
  mlwr->replace_json = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, rbtree_strcpy, free);
  mlwr->buffer = buf_create(100);
  buf_flip(mlwr->buffer); // prepare for read
  mlwr->landmarks[0] = bmstr_create(SCRIPT_START);
  mlwr->landmarks[1] = bmstr_create(LINK_START);
  regcomp_or_die("source name", &(mlwr->source_re), SOURCE_PAT, REG_EXTENDED | REG_NOSUB);
  return mlwr;
}

/*
 * mlwr_destroy
 * Destroys a html monolith writer.
 */
void mlwr_destroy(MLWR_T* mlwr) {
  free(mlwr->search_dir);
  fclose(mlwr->src);
  rbtree_destroy(mlwr->replace_json);
  buf_destroy(mlwr->buffer);
  bmstr_destroy(mlwr->landmarks[0]);
  bmstr_destroy(mlwr->landmarks[1]);
  regfree(&(mlwr->source_re));
  if (mlwr->json_writer) jsonwr_close(mlwr->json_writer);
  if (mlwr->autoclose && mlwr->dest) fclose(mlwr->dest);
  memset(mlwr, 0, sizeof(MLWR_T));
  free(mlwr);
}

/*
 * mlwr_set_dest_name
 * Sets the output directory and file name.
 */
void mlwr_set_dest_name(MLWR_T* mlwr, const char* directory, const char* name) {
  char *dest_path;
  dest_path = make_path_to_file(directory, name);
  mlwr_set_dest_path(mlwr, dest_path);
  free(dest_path);
}

/*
 * mlwr_set_dest_path
 * Sets the full path to the output file.
 */
void mlwr_set_dest_path(MLWR_T* mlwr, const char* path) {
  FILE *file;
  file = fopen(path, "w");
  if (!file) die("Failed to open destination file \"%s\" %s", path, strerror(errno));
  mlwr_set_dest_file(mlwr, file, TRUE);
}

/*
 * mlwr_set_dest_file
 * Sets the output file and if it should be closed automatically.
 */
void mlwr_set_dest_file(MLWR_T* mlwr, FILE* file, BOOLEAN_T close) {
  if (mlwr->dest) die("Destination file already set.\n");
  mlwr->dest = file;
  mlwr->autoclose = close;
}

/*
 * mlwr_replace_json
 * Tell the html monolith writer to stop when it encounters the replaced script
 * and let the user write a Javascript Object Notation variable in its place.
 */
void mlwr_replace_json(MLWR_T* mlwr, const char* replaced_script, const char* variable_name) {
  rbtree_put(mlwr->replace_json, (void*)replaced_script, (void*)variable_name);
}

/*
 * mlwr_output
 * Writes until encountering the next script to be replaced with JSON or the end
 * of the primary source. Returns the variable name if doing a JSON replacement 
 * or NULL on EOF.
 */
const char* mlwr_output(MLWR_T* mlwr) {
  int which;
  BOOLEAN_T bad_name;
  char *name;
  const char *before, *after, *variable, *start_tag, *end_tag;

  if (mlwr->src == NULL) die("Source file already closed.\n");
  if (mlwr->dest == NULL) die("Destination file not set.\n");
  
  // this may be a secondary invocation, so check if we were replacing with JSON
  if (mlwr->json_writer) {
    jsonwr_close(mlwr->json_writer);
    mlwr->json_writer = NULL;
    fprintf(mlwr->dest, ";\n    %s", SCRIPT_CLOSE);
  }
  
  while ((which = buf_fread_until(mlwr->buffer, mlwr->src, mlwr->dest, 2, mlwr->landmarks))) {
    if (which == -1) die("Error reading source\n");
    if (which == 1) {
      before = SCRIPT_START;
      after = SCRIPT_END;
    } else {
      before = LINK_START;
      after = LINK_END;
    }
    assert(!buf_unexpected(mlwr->buffer, before, FALSE));
    name = buf_fread_token(mlwr->buffer, mlwr->src, is_quote, NULL, FALSE, NULL, 500, NULL);
    bad_name = !regexec_or_die("source name", &(mlwr->source_re), name, 0, NULL, 0);
    // ensure we have read enough to check the after chars
    buf_compact(mlwr->buffer);
    while (buf_position(mlwr->buffer) < strlen(after)) {
      if (buf_fread(mlwr->buffer, mlwr->src) == 0) break;
    }
    buf_flip(mlwr->buffer);
    // check everything matches
    if (bad_name || buf_unexpected(mlwr->buffer, after, FALSE)) {
      fputs(before, mlwr->dest);
      fputs(name, mlwr->dest);
      free(name);
      continue;
    }
    if (which == 1 && (variable = rbtree_get(mlwr->replace_json, name))) {
      fprintf(mlwr->dest, "%s\n      var %s = ", SCRIPT_OPEN, variable);
      mlwr->json_writer = jsonwr_open(mlwr->dest, 6, 2, 80);
      free(name);
      return variable;
    } else {
      echo_file(mlwr, which-1, name);
      free(name);
    }
  }
  return NULL;
}

/*
 * mlwr_json_writer
 * Returns the JSON writer for the current JSON replaced script.
 */
JSONWR_T* mlwr_json_writer(MLWR_T* mlwr) {
  return mlwr->json_writer;
}

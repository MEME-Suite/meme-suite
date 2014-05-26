
#include <assert.h>
#include <regex.h>
#include <stdarg.h>
#include <stdbool.h>
#include <sys/types.h>

#include "alph-in.h"
#include "red-black-tree.h"
#include "regex-utils.h"
#include "string-builder.h"

// Stores the compiled regular expression used for parsing.
struct patterns {
  regex_t header;
  regex_t core_single;
  regex_t core_pair;
  regex_t ambig;
};

// The state of the parser.
// In a standalone alphabet it will start in STATE_HEADER and stay
// there until it has seen an alphabet header. For an embeded alphabet
// it will jump straight to STATE_CORE. The parser will stay in
// STATE_CORE until it sees the first ambiguous symbol definition at
// which point it will transition to STATE_AMBIG.
typedef enum {
  STATE_ERROR,
  STATE_HEADER,
  STATE_CORE,
  STATE_AMBIG
} STATE_EN;

// Stores information on a symbol
typedef struct {
  char symbol;
  int colour;
  char *name;
  char complement;
  char *equals;
} ALPH_SYM_T;

// state of the alphabet parser
struct alph_reader {
  // parse input into lines
  bool is_done;
  bool in_string;
  bool in_comment;
  bool last_is_nl;
  bool last_is_nl_start;
  char last_value;
  uint64_t line_num;
  STR_T* line;
  // patterns to match lines
  struct patterns re;
  // parser
  STATE_EN state;
  // data
  int version;
  RBTREE_T* core;
  RBTREE_T* ambigs;
};

// REGULAR EXPRESSION FRAGMENTS
// match a space (POSIX regular expressions require this monstrosity)
#define S "[[:space:]]"
// match a symbol (only alphabetic)
#define SYM "[A-Za-z]"
// match a 6 digit hexadecimal number
#define COLOUR "[0-9A-Fa-f]{6}"
// match quoted text with backslash escapes (should match a JSON string)
// note that this regular expression uses 2 groups so take that into account
// when counting brackets.
#define NAME "\"(([^\\\"]+|\\[\"\\/bfnrt]|\\u[0-9A-Fa-f]{4})*)\""

// REGULAR EXPRESSIONS
// matches the alphabet header
// match[1] = version number
static const char* HEADER_RE = "^"S"*ALPHABET"S"+v([1-9][0-9]*)";
// matches a core symbol without complement
// match[1] = symbol
// match[3] = symbol name (optional)
// match[6] = symbol colour (optional)
static const char* CORE_SINGLE_RE = "^"S"*("SYM")("S"+"NAME")?("S"+("COLOUR"))?"S"*$";
// matches a core symbol and its complementary core symbol
// match[1]  = symbol 1
// match[3]  = symbol 1 name (optional)
// match[6]  = symbol 1 colour (optional)
// match[7]  = symbol 2
// match[9]  = symbol 2 name (optional)
// match[12] = symbol 2 colour (optional)
static const char* CORE_PAIR_RE = "^"S"*("SYM")("S"+"NAME")?("S"+("COLOUR"))?"S"+~"S"+("SYM")("S"+"NAME")?("S"+("COLOUR"))?"S"*$";
// matches a ambiguous symbol and its list of core symbols
// match[1] = ambiguous symbol
// match[3] = ambiguous symbol name (optional)
// match[6] = ambiguous symbol colour (optional)
// match[7] = core symbols
static const char* AMBIG_RE = "^"S"*("SYM")("S"+"NAME")?("S"+("COLOUR"))?"S"+="S"+("SYM"*)"S"*$";

// This just compiles the regular expressions used by the parser.
static void compile_patterns(struct patterns *re) {
  regcomp_or_die("header", &(re->header), HEADER_RE, REG_EXTENDED);
  regcomp_or_die("core single", &(re->core_single), CORE_SINGLE_RE, REG_EXTENDED);
  regcomp_or_die("core pair", &(re->core_pair), CORE_PAIR_RE, REG_EXTENDED);
  regcomp_or_die("ambig", &(re->ambig), AMBIG_RE, REG_EXTENDED);
}

// This frees the previously compiled regular expressions
static void free_patterns(struct patterns *re) {
  regfree(&(re->header));
  regfree(&(re->core_single));
  regfree(&(re->core_pair));
  regfree(&(re->ambig));
}

// This wraps the passed parameters in a ALPH_SYM_T structure
// it does NOT copy the name and equals fields.
static ALPH_SYM_T* alph_sym_create(char symbol, char *name, int32_t colour, char complement, char* equals) {
  ALPH_SYM_T* sym;
  sym = mm_malloc(sizeof(ALPH_SYM_T));
  sym->symbol = symbol;
  sym->colour = colour;
  sym->name = name;
  sym->complement = complement;
  sym->equals = equals;
  return sym;
}

// This frees the ALPH_SYM_T structure and the wrapped parameters
static void alph_sym_destroy(void* a_sym) {
  ALPH_SYM_T* sym;
  sym = (ALPH_SYM_T*)a_sym;
  free(sym->name);
  free(sym);
}

// Initialize the ALPH_READER_T
ALPH_READER_T* alph_reader_create() {
  ALPH_READER_T *reader;
  reader = mm_malloc(sizeof(ALPH_READER_T));
  memset(reader, 0, sizeof(ALPH_READER_T));
  compile_patterns(&(reader->re));
  reader->is_done = false;
  reader->in_string = false;
  reader->in_comment = false;
  reader->last_is_nl = false;
  reader->last_is_nl_start = false;
  reader->last_value = '\0';
  reader->line_num = 0;
  reader->line = str_create(100);
  reader->state = STATE_HEADER;
  // init data
  reader->version = 0;
  reader->core = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, alph_sym_destroy);
  reader->ambigs = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, alph_sym_destroy);

  return reader;
}

// Destroy the ALPH_READER_T
void alph_reader_destroy(ALPH_READER_T *reader) {
  rbtree_destroy(reader->ambigs);
  rbtree_destroy(reader->core);
  str_destroy(reader->line, false);
  free_patterns(&(reader->re));
  memset(reader, 0, sizeof(ALPH_READER_T));
  free(reader);
}

// Return true if the line of text contains only whitespace
static bool is_line_empty(const char *line) {
  int i;
  const char *c;
  for (c = line; *c != '\0'; c++) {
    if (!isspace(*c)) return false;
  }
  return true;
}

// Record an error message for reporting to the calling program
static void error(ALPH_READER_T *reader, const int64_t line_num, char* format, ...) {
  //TODO store errors for reporting
  va_list ap;
  va_start(ap, format);
  vprintf(format, ap);
  va_end(ap);
  printf("\n");
}

// Do an in-place decoding of the backslash escaped, UTF-8 encoded string.
// The backslash escapes will be converted into UTF-8. Any control characters
// will be removed. The text will be truncated to 30 codepoints.
// When an empty name is provided it will be set to the symbol.
static void decode_name(ALPH_READER_T *reader, const int64_t line_num, char symbol, char** name) {
  int32_t codepoint;
  int name_bytes, char_count, offset, dest_offset, code_unit_length, name_length;
  bool keep_letter, warn_disallowed, warn_length;
  char hexnum[5];
  warn_disallowed = false;
  warn_length = false;
  if (name[0] != '\0') {
    // need to parse as UTF-8 with backslash escapes to get correct string
    // length and remove disallowed characters
    name_bytes = strlen(*name);
    name_length = 0;
    offset = 0;
    dest_offset = 0;
    while (offset < name_bytes) {
      keep_letter = true;
      // first convert to a codepoint
      codepoint = unicode_from_string((*name)+offset, name_bytes - offset, &char_count);
      if (codepoint < 0) die("Encoding of alphabet is not valid UTF-8");
      if ((*name)[offset] == '\\') {
        // the regular expression should ensure this is a valid escape sequence
        if ((offset + 1) >= name_bytes) die("Not enough characters to handle escape sequence");
        switch((*name)[offset+1]) {
          // we accept these normal characters
          case '"':
          case '\\':
          case '/':
            codepoint = (*name)[offset+1] - 0x0;
            char_count = 2;
            break;
          // these are all control characters so we reject them
          case 'b':
          case 'f':
          case 'n':
          case 'r':
          case 't':
            char_count = 2;
            keep_letter = false;
            break;
          case 'u':
            // this unicode escape could be anything so we convert it to a codepoint
            if ((offset + 5) >= name_bytes) die("Not enough characters to handle escape sequence");
            char_count = 6;
            strncpy(hexnum, (*name)+(offset+2), 4);
            hexnum[4] = '\0';
            codepoint = strtol(hexnum, NULL, 16);
            break;
        }
      }
      if ((codepoint >= 0x0 && codepoint <= 0x1F) || codepoint == 0x7F || // ASCII range control characters (aka C0)
          (codepoint >= 0x80 && codepoint <= 0x9F) || // C1
          codepoint == 0x2028 || codepoint == 0x2029 || // line separator and paragraph separator
          codepoint == 0x200E || codepoint == 0x200F || (codepoint >= 0x202A && codepoint <= 0x202E) // Bidirectional text control
      ) {
        // these characters are not allowed because they could stuff things up...
        keep_letter = false;
      }
      if (keep_letter) {
        if (name_length < 30) {
          unicode_to_string(codepoint, (*name)+dest_offset, &code_unit_length);
          dest_offset += code_unit_length;
          name_length++;
        } else {
          warn_length = true;
        }
      } else {
        warn_disallowed = true;
      }
      offset += char_count;
    }
    (*name)[dest_offset] = '\0';
    if (dest_offset < name_bytes) {
      *name = mm_realloc(*name, sizeof(char) * (dest_offset + 1));
    }
  }
  // when the name is not set use the symbol
  if ((*name)[0] == '\0') {
    *name = mm_realloc(*name, sizeof(char) * 2);
    (*name)[0] = symbol;
    (*name)[1] = '\0';
  }
  //TODO implement warnings on disallowed characters and overlong names
}

// Store the version
static void process_header(ALPH_READER_T *reader, const int64_t line_num, int version) {
  reader->version = version;
  printf("VERSION: %d\n", reader->version);
}

// check that a core symbol is new and add it to the set of core symbols along
// with all its data.
static void process_core(ALPH_READER_T *reader, const int64_t line_num,
    char symbol, char* name, int colour, char complement) {
  ALPH_SYM_T *sym;
  char sym_str[2];
  decode_name(reader, line_num, symbol, &name);
  sym = alph_sym_create(symbol, name, colour, '\0', NULL);
  sym_str[0] = symbol;
  sym_str[1] = '\0';
  if (!rbtree_make(reader->core, sym_str, sym)) {
    alph_sym_destroy(sym);
    error(reader, line_num, "core symbol %c is already defined", symbol);
  }
}

// process a single core symbol with no complement
static void process_core_single(ALPH_READER_T *reader, const int64_t line_num,
    char symbol, char* name, int colour) {
  process_core(reader, line_num, symbol, name, colour, '\0');
  printf("%c (%s)\n", symbol, name);
}

// process a complement pair of core symbols
static void process_core_pair(ALPH_READER_T *reader, const int64_t line_num,
    char symbol1, char* name1, int colour1, 
    char symbol2, char* name2, int colour2) {
  process_core(reader, line_num, symbol1, name1, colour1, symbol2);
  process_core(reader, line_num, symbol2, name2, colour2, symbol1);
  printf("%c (%s) ~ %c (%s)\n", symbol1, name1, symbol2, name2);
}

// process a ambiguous symbol and the list of equal core symbols
// check that the referenced core symbols have been defined and
// check that the ambiguous symbol is completely new. Add the
// ambiguous symbol to the set of ambiguous symbols.
static void process_ambig(ALPH_READER_T *reader, const int64_t line_num,
    char symbol, char* name, int colour, char *equals) {
  ALPH_SYM_T *sym;
  char *eq_sym, sym_str[2];
  decode_name(reader, line_num, symbol, &name);
  sym_str[1] = '\0';
  // check that the referenced symbols exist in the core set
  for (eq_sym = equals; *eq_sym != '\0'; eq_sym++) {
    sym_str[0] = *eq_sym;
    if (rbtree_find(reader->core, sym_str) == NULL) {
      error(reader, line_num, "required core symbol %c has not been defined", *eq_sym);
    }
  }
  sym_str[0] = symbol;
  sym = alph_sym_create(symbol, name, colour, '\0', equals);
  if (!rbtree_make(reader->ambigs, sym_str, sym)) {
    alph_sym_destroy(sym);
    error(reader, line_num, "ambiguous symbol %c is already defined", symbol);
  }
  printf("%c (%s) = %s\n", symbol, name, equals);
}

// process a line of the file
static void process_line(ALPH_READER_T *reader, const int64_t line_num, const char *line) {
  regmatch_t matches[13];
  // check the line isn't just empty
  if (is_line_empty(line)) return;
  switch (reader->state) {
    case STATE_HEADER:
      if (regexec_or_die("header", &(reader->re.header), line, 2, matches, 0)) {
        process_header(reader, line_num, regex_int(matches+1, line, 0));
        reader->state = STATE_CORE;
      } else {
        error(reader, line_num, "no header line");
        reader->state = STATE_ERROR;
      }
      break;
    case STATE_CORE:
      if (regexec_or_die("core single", &(reader->re.core_single), line, 7, matches, 0)) {
        process_core_single(reader, line_num,
            regex_chr(matches+1, line),
            regex_str(matches+3, line),
            regex_int_with_base(matches+6, line, 16, -1));
        break;
      } else if (regexec_or_die("core pair", &(reader->re.core_pair), line, 13, matches, 0)) {
        process_core_pair(reader, line_num,
            regex_chr(matches+1, line),
            regex_str(matches+3, line),
            regex_int_with_base(matches+6, line, 16, -1),
            regex_chr(matches+7, line),
            regex_str(matches+10, line),
            regex_int_with_base(matches+12, line, 16, -1));
        break;
      }
      // fall through
    case STATE_AMBIG:
      if (regexec_or_die("ambig", &(reader->re.ambig), line, 8, matches, 0)) {
        process_ambig(reader, line_num,
            regex_chr(matches+1, line),
            regex_str(matches+3, line),
            regex_int_with_base(matches+6, line, 16, -1),
            regex_str(matches+7, line));
        reader->state = STATE_AMBIG; // don't allow further core entries
      } else {
        error(reader, line_num, "line did not match any expected patterns");
      }
      break;
    case STATE_ERROR:
      break;
  }
}

// Update the reader with a chunk of text.
// This will dispatch the text as lines caching any incomplete lines.
// Comments will be removed.
void alph_reader_update(ALPH_READER_T *reader, const char *chunk, size_t size, bool end) {
  char value;
  bool is_nl, is_nl_start, is_comment_start;
  int i, offset;
  if (reader->is_done) die("Alphabet reader was already told the input was ended");
  // split into lines
  offset = 0;
  for (i = 0; i < size; i++) {
    is_nl_start = false;
    is_comment_start = false;
    value = chunk[i];
    is_nl = (value == '\n' || value == '\r');
    // check if we've already seen a newline
    if (reader->last_is_nl) {
      // see what the current char is
      if (!is_nl) {
        // not a newline, so line is incremented by previous newline
        reader->line_num++;
        reader->in_comment = false;
        reader->in_string = false; // strings are not multi-line
      } else {
        // current char is a newline, so line is only incremented if 
        // the previous is identical char or it is not a newline beginning
        if (reader->last_value == value || !reader->last_is_nl_start) {
          // previous char was a differnt newline so increment line and reset
          reader->line_num++;
          reader->in_comment = false;
          reader->in_string = false; // strings are not multi-line
          // so by deduction the current char is a newline beginning
          is_nl_start = true;
        }
      }
    } else {
      // previous char is not a newline
      if (is_nl) {
        // so by deduction the current char is a newline beginning
        is_nl_start = true;
      }
    }
    // check to see if we're in a string or comment
    if (!reader->in_comment) {
      if (reader->in_string) {
        if (value == '"' && reader->last_value != '\\') {
          reader->in_string = false;
        }
      } else {
        if (value == '"') {
          reader->in_string = true;
        } else if (value == '#') {
          reader->in_comment = true;
          // send the line up to this point
          is_comment_start = true;
        }
      }
    }
    // update the line parsing variables
    reader->last_value = value;
    reader->last_is_nl = is_nl;
    reader->last_is_nl_start = is_nl_start;

    // now process the lines (with comments removed)
    if ((is_nl_start && !reader->in_comment) || is_comment_start) {
      str_append(reader->line, chunk+offset, (i - offset));
      process_line(reader, reader->line_num, str_internal(reader->line));
      str_clear(reader->line);
    }
    // handle multiple lines in one chunk
    if (is_nl) {
      offset = i + 1;
    }
  }
  // store any left over text
  if (!reader->in_comment) {
    if (end) {
      str_append(reader->line, chunk+offset, (size - offset));
      process_line(reader, reader->line_num, str_internal(reader->line));
      str_clear(reader->line);
    } else {
      str_append(reader->line, chunk+offset, (size - offset));
    }
  }
  if (end) reader->is_done = true;
}

// Get the loaded alphabet.
// This will return NULL if the parser is not done or there are errors.
ALPH_T* alph_reader_alphabet(ALPH_READER_T *reader) {
  return NULL; //TODO stub
}

// load the alphabet from a file.
ALPH_T* alph_load(const char *filename) {
  ALPH_READER_T* reader;
  FILE *fp;
  char chunk[100];
  size_t count;
  ALPH_T *alphabet;
  fp = fopen(filename, "r");
  if (fp == NULL) die("Failed to open alphabet file: %s\n", filename);
  reader = alph_reader_create();
  while (!feof(fp) && !ferror(fp)) {
    count = fread(chunk, sizeof(char), sizeof(chunk)/sizeof(char), fp);
    alph_reader_update(reader, chunk, count, feof(fp));
  }
  if (ferror(fp)) {
    die("IO error reading alphabet file: %s\n", filename);
  }
  fclose(fp);
  alphabet = alph_reader_alphabet(reader);
  alph_reader_destroy(reader);
  return alphabet;
}

// try loading an alphabet
int main(int argc, char **argv) {
  if (argc >= 2) {
    alph_load(argv[1]);
  }
  
  return 0;
}


#include <assert.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <regex.h>
#include <stdarg.h>
#include <stdbool.h>
#include <string.h>
#include <sys/types.h>

#include "alph-in.h"
#include "array-list.h"
#include "linked-list.h"
#include "parser-message.h"
#include "red-black-tree.h"
#include "regex-utils.h"
#include "string-builder.h"

// Stores the compiled regular expression used for parsing.
struct patterns {
  regex_t header;
  regex_t core_single;
  regex_t core_pair;
  regex_t core_oneway;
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

// Store a CIELAB colour
typedef struct {
  double l;
  double a;
  double b;
} LAB_COLOUR_T;

// Stores information on a symbol
typedef struct {
  char symbol;
  int colour;
  char *name;
  char complement;
  char *comprise;
} ALPH_SYM_T;

// state of the alphabet parser
struct alph_reader {
  // parse input into lines
  bool is_done;
  bool had_error;
  bool had_warning;
  bool in_string;
  bool in_comment;
  bool last_is_nl;
  bool last_is_nl_start;
  char last_value;
  int64_t line_num;
  STR_T* line;
  // patterns to match lines
  struct patterns re;
  // parser
  STATE_EN state;
  int version;
  char* alph_name;
  RBTREE_T* core;
  RBTREE_T* ambigs;
  RBTREE_T* aliases;
  bool seen_lower_case;
  bool seen_upper_case;
  LINKLST_T *messages;
};

// REGULAR EXPRESSION FRAGMENTS
// match a space (POSIX regular expressions require this monstrosity)
#define S "[[:space:]]"
// match a symbol (only alphabetic)
#define SYM "[A-Za-z1-9\\.\\*\\-]"
// match a 6 digit hexadecimal number
#define COLOUR "[0-9A-Fa-f]{6}"
// match quoted text with backslash escapes (should match a JSON string)
// note that this regular expression uses 2 groups so take that into account
// when counting brackets.
#define NAME "\"(([^\\\"]+|\\[\"\\/bfnrt]|\\u[0-9A-Fa-f]{4})*)\""

// REGULAR EXPRESSIONS
// matches the alphabet header
// match[1] = version number
// match[3] = alphabet name (optional)
static const char* HEADER_RE = "^"S"*ALPHABET"S"+v([1-9][0-9]*)("S"+"NAME")?";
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
static const char* CORE_PAIR_RE = "^"S"*("SYM")("S"+"NAME")?("S"+("COLOUR"))?"S"*~"S"*("SYM")("S"+"NAME")?("S"+("COLOUR"))?"S"*$";
// matches a core symbol and its one-way complementary core symbol
// match[1] = symbol
// match[3] = symbol name
// match[6] = symbol colour
// match[7] = complement symbol
static const char* CORE_ONEWAY_RE = "^"S"*("SYM")("S"+"NAME")?("S"+("COLOUR"))?"S"*>"S"*("SYM")"S"*$";
// matches a ambiguous symbol and its list of core symbols
// match[1] = ambiguous symbol
// match[3] = ambiguous symbol name (optional)
// match[6] = ambiguous symbol colour (optional)
// match[7] = core symbols
static const char* AMBIG_RE = "^"S"*("SYM")("S"+"NAME")?("S"+("COLOUR"))?"S"*="S"*("SYM"*)"S"*$";

/*
 * Convert a colour in the HSV colourspace into the RGB colourspace.
 * It is easy to create colours in the HSV colourspace but then we need it in
 * the RGB colourspace to actually use.
 */
static int hsv2rgb(double h, double s, double v) {
  double r, g, b, f, p, q, t;
  int i;
  uint8_t red, blue, green;
  int rgb;
  if (s == 0) {
    // achromatic (grey)
    r = v; g = v; b = v;
  } else {
    h /= 60;
    i = floor(h);
    f = h - i;
    p = v * (1.0 - s);
    q = v * (1.0 - (s * f));
    t = v * (1.0 - (s * (1.0 - f)));
    switch (i) {
      case 0:  r = v; g = t; b = p; break;
      case 1:  r = q; g = v; b = p; break;
      case 2:  r = p; g = v; b = t; break;
      case 3:  r = p; g = q; b = v; break;
      case 4:  r = t; g = p; b = v; break;
      default: r = v; g = p; b = q; break;
    }
  }
  red = (uint8_t)round(r * 255.0);
  green = (uint8_t)round(g * 255.0);
  blue = (uint8_t)round(b * 255.0);

  rgb = (red << 16) | (green << 8) | blue;
  return rgb;
}

/*
 * Convert a colour in the RGB colourspace into the CIELAB colourspace.
 * The CIELAB colourspace will allow us to determine how similar colours are.
 */
static LAB_COLOUR_T rgb2lab(int rgb) {
  LAB_COLOUR_T out;
  double red, green, blue, c1, c2, c3, x, y, z;
  // Split into RGB components
  red = ((rgb >> 16) & 0xFF);
  green = ((rgb >> 8) & 0xFF);
  blue = (rgb & 0xFF);

  // =========================================================================
  // Convert RGB into XYZ colourspace
  // =========================================================================

  // start by changing the range to 0 to 1
  c1 = red / 255.0;
  c2 = green / 255.0;
  c3 = blue / 255.0;

  // adjust values
  if (c1 > 0.04045) {
    c1 = (c1 + 0.055) / 1.055;
    c1 = pow(c1, 2.4);
  } else {
    c1 = c1 / 12.92;
  }
  if (c2 > 0.04045) {
    c2 = (c2 + 0.055) / 1.055;
    c2 = pow(c2, 2.4);
  } else {
    c2 = c2 / 12.92;
  }
  if (c3 > 0.04045) {
    c3 = (c3 + 0.055) / 1.055;
    c3 = pow(c3, 2.4);
  } else {
    c3 = c3 / 12.92;
  }
  // adjust range again
  c1 *= 100.0;
  c2 *= 100.0;
  c3 *= 100.0;
  // apply matrix transform
  x = (c1 * 0.4124) + (c2 * 0.3576) + (c3 * 0.1805);
  y = (c1 * 0.2126) + (c2 * 0.7152) + (c3 * 0.0722);
  z = (c1 * 0.0193) + (c2 * 0.1192) + (c3 * 0.9505);

  // =========================================================================
  // Convert XYZ into Lab colourspace
  // =========================================================================

  c1 = x / 95.047;
  c2 = y / 100.0;
  c3 = z / 108.883;

  if (c1 > 0.008856) {
    c1 = pow(c1, 1.0 / 3.0);
  } else {
    c1 = (7.787 * c1) + (16.0 / 116.0);
  }
  if (c2 > 0.008856) {
    c2 = pow(c2, 1.0 / 3.0);
  } else {
    c2 = (7.787 * c2) + (16.0 / 116.0);
  }
  if (c3 > 0.008856) {
    c3 = pow(c3, 1.0 / 3.0);
  } else {
    c3 = (7.787 * c3) + (16.0 / 116.0);
  }
  out.l = (116.0 * c2) - 16;
  out.a = 500.0 * (c1 - c2);
  out.b = 200.0 * (c2 - c3);
  return out;
}

/*
 * lab_dist
 * Calculate how different two colours look.
 */
static double lab_dist(LAB_COLOUR_T lab1, LAB_COLOUR_T lab2) {
  double c1, c2, dc, dl, da, db, dh, dh_squared, first, second, third;
  c1 = sqrt((lab1.l * lab1.l) + (lab1.a * lab1.a));
  c2 = sqrt((lab2.l * lab2.l) + (lab2.a * lab2.a));
  dc = c1 - c2;
  dl = lab1.l - lab2.l;
  da = lab1.a - lab2.a;
  db = lab1.b - lab2.b;
  // we don't want NaN due to rounding errors so fudge things a bit...
  dh_squared = (da * da) + (db * db) - (dc * dc);
  dh = (dh_squared > 0 ? sqrt(dh_squared) : 0);
  first = dl;
  second = dc / (1.0 + (0.045 * c1));
  third = dh / (1.0 + (0.015 * c1));
  return sqrt((first * first) + (second * second) + (third * third));
}

/*
 * compile_patterns
 * This just compiles the regular expressions used by the parser.
 */
static void compile_patterns(struct patterns *re) {
  regcomp_or_die("header", &(re->header), HEADER_RE, REG_EXTENDED);
  regcomp_or_die("core single", &(re->core_single), CORE_SINGLE_RE, REG_EXTENDED);
  regcomp_or_die("core pair", &(re->core_pair), CORE_PAIR_RE, REG_EXTENDED);
  regcomp_or_die("core oneway", &(re->core_oneway), CORE_ONEWAY_RE, REG_EXTENDED);
  regcomp_or_die("ambig", &(re->ambig), AMBIG_RE, REG_EXTENDED);
}

/*
 * free_patterns
 * This frees the previously compiled regular expressions
 */
static void free_patterns(struct patterns *re) {
  regfree(&(re->header));
  regfree(&(re->core_single));
  regfree(&(re->core_pair));
  regfree(&(re->core_oneway));
  regfree(&(re->ambig));
}

/*
 * alph_sym_create
 * This wraps the passed parameters in a ALPH_SYM_T structure
 * it does NOT copy the name and comprise fields.
 */
static ALPH_SYM_T* alph_sym_create(char symbol, char *name, int32_t colour, char complement, char* comprise) {
  ALPH_SYM_T* sym;
  sym = mm_malloc(sizeof(ALPH_SYM_T));
  sym->symbol = symbol;
  sym->colour = colour;
  sym->name = name;
  sym->complement = complement;
  sym->comprise = comprise;
  return sym;
}

/*
 * alph_sym_destroy
 * This frees the ALPH_SYM_T structure and the wrapped parameters
 */
static void alph_sym_destroy(void* a_sym) {
  ALPH_SYM_T* sym;
  sym = (ALPH_SYM_T*)a_sym;
  free(sym->name);
  free(sym->comprise);
  memset(sym, 0, sizeof(ALPH_SYM_T));
  free(sym);
}

/*
 * Compare 2 pointers to single symbols.
 * Order: letters < numbers < symbols
 */
static int symbol_cmp(const void *v1, const void *v2) {
  char c1, c2;
  bool is_letter_1, is_letter_2, is_num_1, is_num_2;
  c1 = *((const char*)v1);
  c2 = *((const char*)v2);
  // Are they letters? We want letters listed first!
  is_letter_1 = ((c1 >= 'A' && c1 <= 'Z') || (c1 >= 'a' && c1 <= 'z'));
  is_letter_2 = ((c2 >= 'A' && c2 <= 'Z') || (c2 >= 'a' && c2 <= 'z'));
  if (is_letter_1) {
    if (is_letter_2) {
      return c1 - c2; // both are letters
    } else {
      return -1; // v1 is a letter (v2 is not)
    }
  } else if (is_letter_2) {
    return 1; // v2 is a letter (v1 is not)
  }
  // Neither are letters, are they numbers? We want numbers listed before symbols!
  is_num_1 = (c1 >= '0' && c1 <= '9');
  is_num_2 = (c2 >= '0' && c2 <= '9');
  if (is_num_1) {
    if (is_num_2) {
      return c1 - c2; // both are numbers
    } else {
      return -1; // v1 is a number (v2 must be a symbol)
    }
  } else if (is_num_2) {
    return 1; // v2 is a number (v1 must be a symbol)
  }
  // both must be a symbol
  return c1 - c2;
}

/*
 * Compare NUL terminated symbol strings.
 * Order: longest < shortest,  letters < numbers < symbols
 */
static int symbol_str_cmp(const void *v1, const void *v2) {
  int len1, len2, i;
  len1 = strlen((const char*)v1);
  len2 = strlen((const char*)v2);
  if (len1 != len2) return len2 - len1;
  for (i = 0; i < len1; i++) {
    if (((const char*)v1)[i] != ((const char*)v2)[i]) {
      return symbol_cmp(((const char*)v1)+i, ((const char*)v2)+i);
    }
  }
  return 0;
}

/*
 * alph_sym_p_compare
 * This compares 2 pointers to ALPH_SYM_T*.
 */
static int alph_sym_p_compare(const void *sym1_p, const void *sym2_p) {
  const ALPH_SYM_T *sym1, *sym2;
  sym1 = *((ALPH_SYM_T**)sym1_p);
  sym2 = *((ALPH_SYM_T**)sym2_p);
  return symbol_cmp(&(sym1->symbol), &(sym2->symbol));
}

/*
 * is_line_empty
 * Return true if the line of text contains only whitespace
 */
static bool is_line_empty(const char *line) {
  int i;
  const char *c;
  for (c = line; *c != '\0'; c++) {
    if (!isspace(*c)) return false;
  }
  return true;
}

/*
 * add_msg
 * Record an error message for reporting to the calling program
 */
static void add_msg(ALPH_READER_T *reader, PARMSG_T *msg) {
  if (msg->severity == SEVERITY_ERROR) {
    reader->had_error = true;
  } else if (msg->severity == SEVERITY_WARNING) {
    reader->had_warning = true;
  }
  linklst_add(msg, reader->messages);
}

/*
 * decode_name
 * Do an in-place decoding of the backslash escaped, UTF-8 encoded string.
 * The backslash escapes will be converted into UTF-8. Any control characters
 * will be removed. The text will be truncated to 30 codepoints.
 * When an empty name is provided it will be set to the symbol.
 */
static void decode_name(ALPH_READER_T *reader, const int64_t line_num, char symbol, char** name) {
  int32_t codepoint;
  int name_bytes, char_count, offset, dest_offset, code_unit_length, name_length;
  bool keep_letter, warn_disallowed, warn_length;
  char hexnum[5];
  warn_disallowed = false;
  warn_length = false;
  if (*name != NULL && (*name)[0] != '\0') {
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
        if (name_length < 40) {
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
  if (*name == NULL || (*name)[0] == '\0') {
    *name = mm_realloc(*name, sizeof(char) * 2);
    (*name)[0] = symbol;
    (*name)[1] = '\0';
  }
  if (warn_length && warn_disallowed) {
    add_msg(reader, parmsg_create(SEVERITY_WARNING, -1, line_num, -1,
          "name of %c contained disallowed characters and was too long", symbol));
  } else if (warn_length) {
    add_msg(reader, parmsg_create(SEVERITY_WARNING, -1, line_num, -1,
        "name of %c was too long", symbol));
  } else if (warn_disallowed) {
    add_msg(reader, parmsg_create(SEVERITY_WARNING, -1, line_num, -1,
        "name of %c contained disallowed characters", symbol));
  }
}

/*
 * Group the symbol by the comprising characters
 */
static void track_alias(ALPH_READER_T *reader, ALPH_SYM_T *sym) {
  RBNODE_T *alias_node;
  bool created;
  ARRAYLST_T *alias_list;
  char *comprise, buffer[2];
  if (sym->comprise) {
    comprise = sym->comprise;
  } else {
    buffer[0] = sym->symbol;
    buffer[1] = '\0';
    comprise = buffer;
  }
  alias_node = rbtree_lookup(reader->aliases, comprise, true, &created);
  if (created) {
    alias_list = arraylst_create();
    rbtree_set(reader->aliases, alias_node, alias_list);
  } else {
    alias_list = (ARRAYLST_T*)rbtree_value(alias_node);
  }
  arraylst_add(sym, alias_list);
}

/*
 * process_header
 * Store the version
 */
static void process_header(ALPH_READER_T *reader, const int64_t line_num, int version, char *name) {
  reader->version = version;
  reader->alph_name = name;
}

/*
 * process_core
 * check that a core symbol is new and add it to the set of core symbols along
 * with all its data.
 */
static void process_core(ALPH_READER_T *reader, const int64_t line_num,
    char symbol, char* name, int colour, char complement) {
  ALPH_SYM_T *sym;
  char sym_str[2];
  decode_name(reader, line_num, symbol, &name);
  sym = alph_sym_create(symbol, name, colour, complement, NULL);
  sym_str[0] = symbol;
  sym_str[1] = '\0';
  if (!rbtree_make(reader->core, sym_str, sym)) {
    alph_sym_destroy(sym);
    add_msg(reader, parmsg_create(SEVERITY_ERROR, -1, line_num, -1,
          "core symbol %c is already defined", symbol));
  } else {
    track_alias(reader, sym);
  }
  if (symbol >= 'A' && symbol <= 'Z') reader->seen_upper_case = true;
  else if (symbol >= 'a' && symbol <= 'z') reader->seen_lower_case = true;
}

/*
 * process_core_single
 * process a single core symbol with no complement
 */
static void process_core_single(ALPH_READER_T *reader, const int64_t line_num,
    char symbol, char* name, int colour) {
  process_core(reader, line_num, symbol, name, colour, '\0');
}

/*
 * process_core_oneway
 * process a single core symbol with a one-way complement
 */
static void process_core_oneway(ALPH_READER_T *reader, const int64_t line_num,
    char symbol, char* name, int colour, char complement) {
  process_core(reader, line_num, symbol, name, colour, complement);
}

/*
 * process_core_pair
 * process a complement pair of core symbols
 */
static void process_core_pair(ALPH_READER_T *reader, const int64_t line_num,
    char symbol1, char* name1, int colour1, 
    char symbol2, char* name2, int colour2) {
  process_core(reader, line_num, symbol1, name1, colour1, symbol2);
  process_core(reader, line_num, symbol2, name2, colour2, symbol1);
}

/*
 * process_ambig
 * process a ambiguous symbol and the list of equal core symbols
 * check that the referenced core symbols have been defined and
 * check that the ambiguous symbol is completely new. Add the
 * ambiguous symbol to the set of ambiguous symbols.
 */
static void process_ambig(ALPH_READER_T *reader, const int64_t line_num,
    char symbol, char* name, int colour, char *comprise) {
  ALPH_SYM_T *sym;
  char *eq_sym, sym_str[2];
  char *a, *b;
  bool duplicate;
  int ncomprise;
  decode_name(reader, line_num, symbol, &name);
  // Ensure comprise is sorted and there are no duplicates.
  // Note that we allow comprise to be empty!
  // This is to allow specifing symbols that should be treated like a gap.
  ncomprise = strlen(comprise);
  if (ncomprise > 1) {
    // sort
    qsort(comprise, ncomprise, sizeof(char), symbol_cmp);
    // scan to remove duplicates
    duplicate = false;
    a = comprise;
    b = comprise+1;
    while (*b != '\0') {
      if (*a != *b) {
        a++;
        *a = *b;
        b++;
      } else {
        duplicate = true;
        b++;
      }
    }
    a++;
    *a = '\0';
    if (duplicate) {
      add_msg(reader, parmsg_create(SEVERITY_WARNING, -1, line_num, -1,
            "ambiguous symbol %c has a duplication in the comprising symbols", symbol));
    }
  }
  // check that the referenced symbols exist in the core set
  sym_str[1] = '\0';
  for (eq_sym = comprise; *eq_sym != '\0'; eq_sym++) {
    sym_str[0] = *eq_sym;
    if (rbtree_find(reader->core, sym_str) == NULL) {
      add_msg(reader, parmsg_create(SEVERITY_ERROR, -1, line_num, -1,
            "required core symbol %c has not been defined", *eq_sym));
    }
  }
  sym_str[0] = symbol;
  sym = alph_sym_create(symbol, name, colour, '\0', comprise);
  if (!rbtree_make(reader->ambigs, sym_str, sym)) {
    alph_sym_destroy(sym);
    add_msg(reader, parmsg_create(SEVERITY_ERROR, -1, line_num, -1,
          "ambiguous symbol %c is already defined", symbol));
  } else {
    track_alias(reader, sym);
  }
  if (symbol >= 'A' && symbol <= 'Z') reader->seen_upper_case = true;
  else if (symbol >= 'a' && symbol <= 'z') reader->seen_lower_case = true;
}

/*
 * check_complements
 * Ensure that all referenced complement symbols actually exist.
 */
static void check_complements(ALPH_READER_T *reader) {
  RBNODE_T *node;
  ALPH_SYM_T *sym;
  char sym_str[2];
  sym_str[1] = '\0';
  for (node = rbtree_first(reader->core); node != NULL; node = rbtree_next(node)) {
    sym = (ALPH_SYM_T*)rbtree_value(node);
    if (sym->complement == '\0') continue; // no complement
    sym_str[0] = sym->complement;
    if (rbtree_find(reader->core, sym_str) == NULL) {
      add_msg(reader, parmsg_create(SEVERITY_ERROR, -1, reader->line_num, -1, 
            "core symbol %c has complement %c which has not been defined",
            sym->symbol, sym->complement));
    }
  }
}

/*
 * set_missing_colours
 * This assigns colours to the symbols that don't have them.
 */
static void set_missing_colours(ALPH_READER_T *reader) {
  RBTREE_T *unique_colours;
  RBNODE_T *node;
  ALPH_SYM_T *sym, *sym2;
  int ncolours, *colours, best, i, j;
  LAB_COLOUR_T *lab_colours, lab_colour;
  double hue, sat, light, step, min, value;
  // 1) Count the number of unique colours already assigned and
  //    the number of symbols with no assigned colour. If a ambiguous symbol
  //    does not have an assigned colour then assume the colour is black and
  //    exclude it from the count. This total will be referred to as X.
  unique_colours = rbtree_create(rbtree_intcmp, rbtree_intcpy, free, NULL, NULL);
  ncolours = 0;
  for (node = rbtree_first(reader->core); node != NULL; node = rbtree_next(node)) {
    sym = (ALPH_SYM_T*)rbtree_value(node);
    if (sym->colour == -1) {
      ncolours++;
    } else {
      if (rbtree_make(unique_colours, &(sym->colour), NULL)) ncolours++;
    }
  }
  for (node = rbtree_first(reader->ambigs); node != NULL; node = rbtree_next(node)) {
    sym = (ALPH_SYM_T*)rbtree_value(node);
    if (sym->colour != -1) {
      if (rbtree_make(unique_colours, &(sym->colour), NULL)) ncolours++;
    }
  }
  // 2) Generate X evenly distributed colours in the HSV colourspace and convert to RGB and Lab.
  hue = 0; // red
  sat = 1.0;
  light = 0.4;
  step = 360.0 / ncolours;
  colours = mm_malloc(sizeof(int) * ncolours);
  lab_colours = mm_malloc(sizeof(LAB_COLOUR_T) * ncolours);
  for (i = 0; i < ncolours; i++) {
    colours[i] = hsv2rgb((hue + (step * i)), sat, light);
    lab_colours[i] = rgb2lab(colours[i]);
  }
  // 3) For each of the unique colours find the closest colour in the X
  //    generated colours and remove it.
  for (node = rbtree_first(unique_colours); node != NULL; node = rbtree_next(node)) {
    lab_colour = rgb2lab(*((int*)rbtree_key(node)));
    min = DBL_MAX;
    best = -1;
    for (i = 0; i < ncolours; i++) {
      if (colours[i] == -1) continue;
      value = lab_dist(lab_colour, lab_colours[i]);
      if (value < min) {
        min = value;
        best = i;
      }
    }
    assert(best != -1);
    colours[best] = -1;
  }
  // done with the lab colorspace
  free(lab_colours);
  rbtree_destroy(unique_colours);
  // 4) Assign the remaining colours to the core symbols that don't have a colour
  for (i = 0, node = rbtree_first(reader->core); node != NULL; node = rbtree_next(node)) {
    sym = (ALPH_SYM_T*)rbtree_value(node);
    if (sym->colour == -1) {
      while (colours[i] == -1) i++;
      sym->colour = colours[i];
      i++;
    }
  }
  // finished with generated colours
  free(colours);
  // 5) Set any ambiguous symbols without a colour to black unless they alias a core symbol
  for (node = rbtree_first(reader->ambigs); node != NULL; node = rbtree_next(node)) {
    sym = (ALPH_SYM_T*)rbtree_value(node);
    if (sym->colour == -1) {
      if (strlen(sym->comprise) == 1) {
        sym2 = (ALPH_SYM_T*)rbtree_get(reader->core, sym->comprise);
        sym->colour = sym2->colour;
      } else {
        sym->colour = 0; // black in RGB
      }
    }
  }
}

/*
 * Tries to find a complement for every ambiguous character
 */
static void set_missing_complements(ALPH_READER_T *reader) {
  RBNODE_T *node;
  ALPH_SYM_T *sym, *core;
  ARRAYLST_T *list;
  int ncore, i;
  char *a, *b, *opposite, s[2];
  s[1] = '\0';
  // allocate enough space for opposite to fit all core letters
  ncore = rbtree_size(reader->core);
  opposite = mm_malloc(sizeof(char) * (ncore + 1));
  opposite[rbtree_size(reader->core)] = '\0';
  for (node = rbtree_first(reader->ambigs); node != NULL; node = rbtree_next(node)) {
    sym = (ALPH_SYM_T*)rbtree_value(node);
    if (sym->complement == '\0') {
      // complement the comprising symbols
      for (i = 0; sym->comprise[i]; i++) {
        s[0] = sym->comprise[i];
        core = (ALPH_SYM_T*)rbtree_get(reader->core, s);
        if (!core->complement) goto next_ambig;
        opposite[i] = core->complement;
      }
      opposite[i] = '\0';
      if (i > 1) {
        // sort
        qsort(opposite, i, sizeof(char), symbol_cmp);
        // for DNA there should be no duplicates but this is future proofing
        // for oneway complementing (which may or may not be ever implemented)
        a = opposite; b = opposite+1;
        while (*b != '\0') {
          if (*a != *b) {
            a++; *a = *b; b++;
          } else {
            b++;
          }
        }
        a++;
        *a = '\0';
      }
      // lookup the complement
      list = (ARRAYLST_T*)rbtree_get(reader->aliases, opposite);
      if (!list) goto next_ambig;
      sym->complement = ((ALPH_SYM_T*)arraylst_get(0, list))->symbol;
    }
next_ambig: ;
  }
  free(opposite);
}

/*
 * sort_aliases
 * Sorts each of the lists of alias so the primary symbol is first.
 */
static void sort_aliases(ALPH_READER_T *reader) {
  RBNODE_T *node;
  ARRAYLST_T *list;
  for (node = rbtree_first(reader->aliases); node != NULL; node = rbtree_next(node)) {
    list = (ARRAYLST_T*)rbtree_value(node);
    arraylst_qsort(alph_sym_p_compare, list);
  }
}

/*
 * cleanup_alias_list
 * Frees memory used by an alias list. Does not touch the contained symbols as
 * they are assumed to be managed elsewhere.
 */
static void cleanup_alias_list(void* list) {
  // the referenced symbols will be destroyed
  // with the core and ambigs rbtree
  arraylst_destroy(NULL, (ARRAYLST_T*)list);
}

/*
 * alph_reader_create
 * Initialize the ALPH_READER_T
 */
ALPH_READER_T* alph_reader_create() {
  ALPH_READER_T *reader;
  reader = mm_malloc(sizeof(ALPH_READER_T));
  memset(reader, 0, sizeof(ALPH_READER_T));
  compile_patterns(&(reader->re));
  reader->is_done = false;
  reader->had_error = false;
  reader->had_warning = false;
  reader->in_string = false;
  reader->in_comment = false;
  reader->last_is_nl = false;
  reader->last_is_nl_start = false;
  reader->last_value = '\0';
  reader->line_num = 0;
  reader->line = str_create(100);
  reader->state = STATE_HEADER;
  reader->version = 0;
  reader->alph_name = NULL;
  reader->core = rbtree_create(symbol_str_cmp, rbtree_strcpy, free, NULL, alph_sym_destroy);
  reader->ambigs = rbtree_create(symbol_str_cmp, rbtree_strcpy, free, NULL, alph_sym_destroy);
  reader->aliases = rbtree_create(symbol_str_cmp, rbtree_strcpy, free, NULL, cleanup_alias_list);
  reader->seen_lower_case = false;
  reader->seen_upper_case = false;
  reader->messages = linklst_create();
  return reader;
}

/*
 * alph_reader_destroy
 * Destroy the ALPH_READER_T
 */
void alph_reader_destroy(ALPH_READER_T *reader) {
  linklst_destroy_all(reader->messages, parmsg_destroy);
  rbtree_destroy(reader->ambigs);
  rbtree_destroy(reader->core);
  rbtree_destroy(reader->aliases);
  free(reader->alph_name);
  str_destroy(reader->line, false);
  free_patterns(&(reader->re));
  memset(reader, 0, sizeof(ALPH_READER_T));
  free(reader);
}

/*
 * alph_reader_header
 * Adds the header bypassing the text processing.
 */
void alph_reader_header(ALPH_READER_T *reader, int version, const char *name) {
  if (reader->state != STATE_HEADER) die("Alphabet header must be specified first!");
  process_header(reader, -1, version, (name == NULL ? NULL : strdup(name)));
  reader->state = STATE_CORE;
}

/*
 * alph_reader_core
 * Adds a core symbol bypassing the text processing.
 */
void alph_reader_core(ALPH_READER_T *reader, char symbol, const char* name, int colour, char complement) {
  if (reader->state != STATE_CORE) die("Alphabet core symbols must be specified before ambiguous symbols!");
  process_core(reader, -1, symbol, (name == NULL ? NULL : strdup(name)), colour, complement);
}

/*
 * alph_reader_ambig
 * Adds a ambiguous symbol bypassing the text processing.
 */
void alph_reader_ambig(ALPH_READER_T *reader, char symbol, const char* name, int colour, const char *comprise) {
  if (reader->state != STATE_CORE && reader->state != STATE_AMBIG) die("Alphabet header must be specified first!");
  if (reader->state == STATE_CORE) check_complements(reader);
  process_ambig(reader, -1, symbol, (name == NULL ? NULL : strdup(name)), colour, strdup(comprise));
  reader->state = STATE_AMBIG;
}

/*
 * alph_reader_done
 * Finalize the input.
 */
void alph_reader_done(ALPH_READER_T *reader) {
  RBNODE_T *node;
  if (!reader->is_done) {
    if (reader->state != STATE_AMBIG) check_complements(reader);
    set_missing_colours(reader);
    sort_aliases(reader);
    set_missing_complements(reader);
    // check we have a wildcard
    node = rbtree_first(reader->aliases);
    if (node == NULL || strlen(((ALPH_SYM_T*)arraylst_get(0, (ARRAYLST_T*) rbtree_value(node)))->comprise) != rbtree_size(reader->core)) {
      add_msg(reader, parmsg_create(SEVERITY_WARNING, -1, -1, -1, "no wildcard symbol in alphabet"));
    }
  }
  reader->is_done = true;
}

/*
 * alph_reader_line
 * Process a line of the file.
 */
void alph_reader_line(ALPH_READER_T *reader, const char *line) {
  regmatch_t matches[13];
  // check the line isn't just empty
  if (is_line_empty(line)) {
    reader->line_num++;
    return;
  }
  switch (reader->state) {
    case STATE_HEADER:
      if (regexec_or_die("header", &(reader->re.header), line, 5, matches, 0)) {
        process_header(reader, reader->line_num, regex_int(matches+1, line, 0), regex_str(matches+3, line));
        reader->state = STATE_CORE;
      } else {
        add_msg(reader, parmsg_create(SEVERITY_ERROR, -1, reader->line_num, -1,
              "no header line"));
        reader->state = STATE_ERROR;
      }
      break;
    case STATE_CORE:
      if (regexec_or_die("core single", &(reader->re.core_single), line, 7, matches, 0)) {
        process_core_single(reader, reader->line_num,
            regex_chr(matches+1, line),
            regex_str(matches+3, line),
            regex_int_with_base(matches+6, line, 16, -1));
        break;
      } else if (regexec_or_die("core pair", &(reader->re.core_pair), line, 13, matches, 0)) {
        process_core_pair(reader, reader->line_num,
            regex_chr(matches+1, line),
            regex_str(matches+3, line),
            regex_int_with_base(matches+6, line, 16, -1),
            regex_chr(matches+7, line),
            regex_str(matches+10, line),
            regex_int_with_base(matches+12, line, 16, -1));
        break;
      } else if (regexec_or_die("core oneway", &(reader->re.core_oneway), line, 8, matches, 0)) {
        process_core_oneway(reader, reader->line_num,
            regex_chr(matches+1, line),
            regex_str(matches+3, line),
            regex_int_with_base(matches+6, line, 16, -1),
            regex_chr(matches+7, line));
        add_msg(reader, parmsg_create(SEVERITY_ERROR, -1, reader->line_num, -1,
              "currently one-way complements are not supported"));
        break;
      }
      // fall through
    case STATE_AMBIG:
      if (regexec_or_die("ambig", &(reader->re.ambig), line, 8, matches, 0)) {
        if (reader->state == STATE_CORE) check_complements(reader);
        process_ambig(reader, reader->line_num,
            regex_chr(matches+1, line),
            regex_str(matches+3, line),
            regex_int_with_base(matches+6, line, 16, -1),
            regex_str(matches+7, line));
        reader->state = STATE_AMBIG; // don't allow further core entries
      } else {
        add_msg(reader, parmsg_create(SEVERITY_ERROR, -1, reader->line_num, -1,
              "line \"%s\" did not match any expected patterns", line));
      }
      break;
    case STATE_ERROR:
      break;
  }
  reader->line_num++;
}

/*
 * alph_reader_update
 * Update the reader with a chunk of text.
 * This will dispatch the text as lines caching any incomplete lines.
 * Comments will be removed.
 */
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
        reader->in_comment = false;
        reader->in_string = false; // strings are not multi-line
      } else {
        // current char is a newline, so line is only incremented if 
        // the previous is identical char or it is not a newline beginning
        if (reader->last_value == value || !reader->last_is_nl_start) {
          // previous char was a differnt newline so increment line and reset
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
      alph_reader_line(reader, str_internal(reader->line));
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
      alph_reader_line(reader, str_internal(reader->line));
      str_clear(reader->line);
    } else {
      str_append(reader->line, chunk+offset, (size - offset));
    }
  }
  if (end) alph_reader_done(reader);
}

/*
 * add_encoding
 * Adds a letter to an encoding array. If the alphabet is is specified in
 * all upper case or all lower case then we accept the opposite case letters,
 * this does not effect numbers or punctuation symbols.
 */
static inline void add_encoding(uint8_t* encode, bool both_case, char symbol, uint8_t index) {
  encode[(uint8_t)symbol] = index;
  if (both_case) {
    if (symbol >= 'A' && symbol <= 'Z') { // convert to lower case
      encode[(uint8_t)symbol + 32] = index;
    } else if (symbol >= 'a' && symbol <= 'z') { // convert to upper case
      encode[(uint8_t)symbol - 32] = index;
    } // else not alphabetic and hence no other case option
  }
}

/*
 * alph_reader_alphabet
 * Get the loaded alphabet.
 * This will return NULL if the parser is not done or there are errors.
 */
ALPH_T* alph_reader_alphabet(ALPH_READER_T *reader) {
  ALPH_T *alphabet;
  RBNODE_T *node;
  ALPH_SYM_T *sym;
  char symbol[2], alias;
  char *temp_complements;
  ARRAYLST_T *alias_list;
  int i, j, nfull, ncomprise;
  bool both_case;
  // check that we have all the information to do this
  if (!reader->is_done || reader->had_error) return NULL;
  // see if we should treat uppercase and lowercase the same
  both_case = reader->seen_lower_case != reader->seen_upper_case;
  // count the total number of symbols in the alphabet
  nfull = rbtree_size(reader->aliases);
  // initilise tempory storage for complement symbols
  temp_complements = mm_malloc(sizeof(char) * (nfull + 1));
  // allocate memory for a new alphabet
  alphabet = mm_malloc(sizeof(ALPH_T));
  memset(alphabet, 0, sizeof(ALPH_T));
  // initially there is one owner
  alphabet->references = 1;
  // clear flags
  alphabet->flags = 0;
  // set the number of core symbols
  alphabet->ncore = rbtree_size(reader->core);
  // set the total number of symbols
  alphabet->nfull = nfull;
  // Now allocate some memory for fields. Note that we always allocate an 
  // extra position for the error state at index 0.
  // Allocate symbols (allocate extra for null byte as well as error state)
  alphabet->symbols = mm_malloc(sizeof(char) * (nfull + 2));
  // Allocate aliases
  alphabet->aliases = mm_malloc(sizeof(char*) * (nfull + 1));
  // Allocate names.
  alphabet->names = mm_malloc(sizeof(char*) * (nfull + 1));
  // Allocate colours.
  alphabet->colours = mm_malloc(sizeof(uint32_t) * (nfull + 1));
  // Allocate comprising symbol counts.
  alphabet->ncomprise = mm_malloc(sizeof(uint8_t) * (nfull + 1));
  // allocate comprising symbol lists
  alphabet->comprise = mm_malloc(sizeof(uint8_t*) * (nfull + 1));
  // Allocate complements
  alphabet->complement = mm_malloc(sizeof(uint8_t) * (nfull + 1));
  // set the values for the ERROR state
  alphabet->symbols[0] = '?';
  alphabet->aliases[0] = strdup("");
  alphabet->names[0] = strdup("Unknown");
  alphabet->ncomprise[0] = 0;
  alphabet->comprise[0] = mm_malloc(sizeof(uint8_t));
  alphabet->comprise[0][0] = 0;
  alphabet->complement[0] = 0;
  // initialize the mapping
  for (i = 0; i <= UCHAR_MAX; i++) {
    alphabet->encode[i] = 0;
    alphabet->encode2core[i] = 0;
  }
  // now iterate over the core symbols
  symbol[1] = '\0';
  for (i = 1, node = rbtree_first(reader->core); node != NULL; i++, node = rbtree_next(node)) {
    sym = (ALPH_SYM_T*)rbtree_value(node);
    alphabet->symbols[i] = sym->symbol;
    // name should have been set
    assert(sym->name != NULL && sym->name[0] != '\0');
    alphabet->names[i] = strdup(sym->name);
    // colour should have been set
    assert(sym->colour >= 0);
    alphabet->colours[i] = sym->colour;
    // assign the mapping of symbol to index
    add_encoding(alphabet->encode, both_case, sym->symbol, i);
    add_encoding(alphabet->encode2core, both_case, sym->symbol, i);
    // core symbols comprise themselves only
    alphabet->ncomprise[i] = 1;
    alphabet->comprise[i] = mm_malloc(sizeof(uint8_t) * 2);
    alphabet->comprise[i][0] = i;
    alphabet->comprise[i][1] = 0; // zero terminate comprising symbols
    // can't do the complement in this loop because we're still creating the encode array
    temp_complements[i] = sym->complement;
    // now count the aliases
    symbol[0] = sym->symbol;
    alias_list = (ARRAYLST_T*)rbtree_get(reader->aliases, symbol);
    // the first item in the list is the core symbol so don't store it
    // however we need to allocate space for the null byte so don't subtract 1.
    alphabet->aliases[i] = mm_malloc(sizeof(char) * arraylst_size(alias_list));
    for (j = 1; j < arraylst_size(alias_list); j++) {
      alias = ((ALPH_SYM_T*)arraylst_get(j, alias_list))->symbol;
      alphabet->aliases[i][j-1] = alias;
      // assign the mapping of symbol to index
      add_encoding(alphabet->encode, both_case, alias, i);
      add_encoding(alphabet->encode2core, both_case, alias, i);
    }
    alphabet->aliases[i][arraylst_size(alias_list) - 1] = '\0';
  }
  // set the wildcard to be the symbol that equals the most core symbols
  alphabet->wildcard = (nfull > alphabet->ncore ? i : 0);
  // iterate over the ambiguous symbols
  for (node = rbtree_first(reader->aliases); node != NULL; node = rbtree_next(node)) {
    alias_list = (ARRAYLST_T*)rbtree_value(node);
    sym = (ALPH_SYM_T*)arraylst_get(0, alias_list);
    // skip core symbols
    if (sym->comprise == NULL) continue;
    // set the symbol
    alphabet->symbols[i] = sym->symbol;
    // name should have been set
    assert(sym->name != NULL && sym->name[0] != '\0');
    alphabet->names[i] = strdup(sym->name);
    // colour should have been set
    assert(sym->colour >= 0);
    alphabet->colours[i] = sym->colour;
    // can't set the complement in the loop as the encode array has not been finished
    temp_complements[i] = sym->complement;
    // count the number of comprising symbols
    ncomprise = strlen(sym->comprise);
    alphabet->ncomprise[i] = ncomprise;
    alphabet->comprise[i] = mm_malloc(sizeof(uint8_t) * (ncomprise + 1));
    for (j = 0; j < ncomprise; j++) {
      alphabet->comprise[i][j] = alphabet->encode2core[(uint8_t)sym->comprise[j]];
    }
    alphabet->comprise[i][j] = 0; // zero terminate comprising symbols
    // assign the mapping of symbol to index
    add_encoding(alphabet->encode, both_case, sym->symbol, i);
    // the first item in the list is this symbol so don't store it
    // however we need to allocate space for the null byte so don't subtract 1.
    alphabet->aliases[i] = mm_malloc(sizeof(char) * arraylst_size(alias_list));
    for (j = 1; j < arraylst_size(alias_list); j++) {
      alias = ((ALPH_SYM_T*)arraylst_get(j, alias_list))->symbol;
      alphabet->aliases[i][j-1] = alias;
      // assign the mapping of symbol to index
      add_encoding(alphabet->encode, both_case, alias, i);
    }
    alphabet->aliases[i][arraylst_size(alias_list) - 1] = '\0';
    i++;
  }
  // null terminate symbols
  alphabet->symbols[i] = '\0';
  // set the complements
  for (i = 1; i <= nfull; i++) {
    alphabet->complement[i] = alphabet->encode[(uint8_t)temp_complements[i]];
  }
  free(temp_complements);
  // set alphabet name
  if (reader->alph_name == NULL || strlen(reader->alph_name) == 0) {
    // when no name set, copy the core symbols as the alphabet name
    alphabet->alph_name = mm_malloc(sizeof(char) * (alphabet->ncore + 1));
    strncpy(alphabet->alph_name, alphabet->symbols+1, alphabet->ncore);
    alphabet->alph_name[alphabet->ncore] = '\0';
  } else {
    alphabet->alph_name = strdup(reader->alph_name);
  }
  // create safe encoding arrays
  for (i = 0; i <= UCHAR_MAX; i++) {
    alphabet->encodesafe[i] = (alphabet->encode[i] ? alphabet->encode[i] : alphabet->wildcard) - 1;
    alphabet->encodesafe2core[i] = (alphabet->encode2core[i] ? alphabet->encode2core[i] : alphabet->wildcard) - 1;
  }
  return alphabet;
}

/*
 * alph_reader_had_warning
 * Return true if an input caused a recoverable warning.
 */
bool alph_reader_had_warning(ALPH_READER_T *reader) {
  return reader->had_warning;
}

/*
 * alph_reader_had_error
 * Return true if an input caused an unrecoverable error.
 */
bool alph_reader_had_error(ALPH_READER_T *reader) {
  return reader->had_error;
}

/*
 * alph_reader_has_message
 * Check if there are any pending warning or error mesages.
 */
bool alph_reader_has_message(ALPH_READER_T *reader) {
  return (linklst_size(reader->messages) > 0);
}

/*
 * alph_reader_next_message
 * Return the next pending warning or error message.
 * The caller is responsible for freeing memory.
 */
PARMSG_T* alph_reader_next_message(ALPH_READER_T *reader) {
  return (PARMSG_T*)linklst_pop(reader->messages);
}


#ifdef MAIN
// try loading an alphabet
int main(int argc, char **argv) {
  ALPH_T *alphabet, *dna, *rna, *protein;
  if (argc >= 2) {
    dna = alph_dna();
    rna = alph_rna();
    protein = alph_protein();
    alphabet = alph_load(argv[1], true);
    if (alphabet != NULL) {
      alph_print(alphabet, true, stdout);
      if (alph_equal(dna, alphabet)) {
        fprintf(stdout, "Alphabet equals builtin DNA!\n");
      }
      if (alph_equal(rna, alphabet)) {
        fprintf(stdout, "Alphabet equals builtin RNA!\n");
      }
      if (alph_equal(protein, alphabet)) {
        fprintf(stdout, "Alphabet equals builtin Protein!\n");
      }
      alph_release(alphabet);
    }
    alph_release(dna);
    alph_release(rna);
    alph_release(protein);
  }
  return 0;
}
#endif

/* ----------------------- Implementation -----------------------------

  Module name   : ceqlogo.c

  Description: Create logos for a given set of motifs/PWMs.

  Author   : S. Maetschke

  Copyright: Institute for Molecular Bioscience (IMB)

------------------------------------------------------------------------ */


/* ---------------------------- Includes ------------------------------- */
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdarg.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#include "macros.h"
#include "matrix.h"
#include "alphabet.h"
#include "string-builder.h"
#include "motif.h"
#include "user.h"
#include "utils.h"
#include "motif-in.h"
#include "config.h"
#include "dir.h"
#include "eps2png.h"

#include "ceqlogo.h"



/* ----------------------- Global Constants ---------------------------- */
/* Path to the template file */
#define TEMPLATE_SVG "template.svg"
/* Path to the template file */
#define TEMPLATE_EPS "template.eps"
/* Flags to pass to Ghostscript */
#define GHOSTSCRIPT_FLAGS " -q -r100 -dSAFER -dBATCH -dNOPAUSE " \
  "-dDOINTERPOLATE -sDEVICE=pngalpha -dBackgroundColor=16#FFFFFF " \
  "-dTextAlphaBits=4 -dGraphicsAlphaBits=4 -dEPSCrop -sOutputFile="

/* Flags to pass to convert when a modern version of Ghostscript is unavaliable */
#define CONVERT_FLAGS ""

/* ----------------------- Global Types -------------------------------- */

/** Set of logo line specific parameters */
typedef struct
{
  MATRIX_T* mat;      /* PWM of the logo */
  ALPH_T    alphabet; /* Alphabet used by the PWM */
  int       snum;     /* Number of samples the PWM is derived from. Can be 0 */
  int       ltrim;    /* Number of positions from the left to display trimmed */
  int       rtrim;   /* Number of positions from the right to display trimmed */
  int       shift;    /* horizontal shift of a logo line */
  char*     label;    /* label for the logo line */
} LP_LINE_T;

/** Set of general logo parameters that get replaced within the template file*/
typedef struct
{
  int             initialized;   /* Flag that the parameters are initialized */
  int             is_nucleotide; /* Nucleotide or amino acid logo */
  int             is_reversecomp;/* Reverse complement or normal logo */
  char**          names;         /* parameter names */
  char**          values;        /* parameter values */
  int             p_num;         /* number of parameters (names, values) */
  LP_LINE_T*      lines;         /* logo line specific parameters */
  int             l_num;         /* number of logo lines */
} LP_PARAMS_T;

/** Describes a letter and its heigth within the letter stack of a logo */
typedef struct lstack_t {
  double height;
  char   letter;
} LSTACK_T;

/* -------------------------- Testing Local Variables -------------------------- */
/* Number of failed tests. */
static int T_failed;

/* Number of tests performed */
static int T_counter;

/* Level of verbosity 0..3 */
static int T_verbose = 1;

/* ------------------------- Testing Functions -------------------------- */

/*
  Description   : Counts the number of performed tests.
    expression  : Test expression.
  Parameter     :
  Example       :
    T_count(expression);
*/
static void T_count(char *expression) {
  T_counter++;
  if(T_verbose == 2) {
    fprintf(stdout, ".");
  } else if(T_verbose == 3) {
    fprintf(stdout, "    %3d: %s\n", T_counter, expression);
  }
}

/*
  Description   : Prints the test location information.
  Parameter     :
    line        : Line number.
    file        : File name.
  Example       :
    T_print_location(__LINE__, __FILE__);
*/
static void T_print_location(int line, char *file) {
  fprintf(stderr, "   file    : %s\n", file);
  fprintf(stderr, "   line    : %d\n", line);
  fprintf(stderr, "   number  : %d\n", T_counter);
  T_failed++;
}
/*
  Description   : Setter for the level of verbosity for the tests.
  Parameter     :
  verbose_level : 0: only failures are reported
                  1: tested file is reported
                  2: file and number of test performed are reported
                  3: the individual tests are reported.
  Example       :
    T_set_verbose(1);
*/
static void T_set_verbose(int verbose_level) {
  T_verbose = verbose_level;
}

/*
  Description   : Starts the test.
  Parameter     :
    filename  : Name of the module/file to test.
  Example       :
    T_start(__FILE__);
    T_end();
*/
#define T_start() _T_start(__FILE__)
static void _T_start(char *filename) {
  if(T_verbose > 0)
    fprintf(stdout, "test: %s\n", filename);
  T_failed = 0;
  T_counter = 0;
}

/*
  Description   : Ends the test.
  Parameter     :
  Example       :
    T_start(__FILE__);
    T_end();
*/
static void T_end() {
  if(!T_failed) {
    if(T_verbose == 1) {
      fprintf(stdout, " => OK\n");
    } else if (T_verbose > 1) {
      fprintf(stdout, " %d tests\n => OK\n", T_counter);
    }
  }
}

/*
  Description   : Tests for NULL.
  Parameter     :
    acutal      : Actual value.
  Example       :
    T_is_null(p);
*/
#define T_is_null(actual) _T_is_null(#actual, (actual), __LINE__, __FILE__)
static void _T_is_null(char* expression, void* actual, int line, char *file) {
  T_count(expression);
  if(actual != NULL) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: NULL\n");
    fprintf(stderr, "   actual  : %p\n", actual);
    T_print_location(line, file);
  }
}

/*
  Description   : Tests string values.
  Parameter     :
      expected  : Expected value.
      actual    : Actual value.
  Example       :
    T_string("hello", "world");
*/
#define T_string(expected, actual) _T_string(#actual, (expected), (actual), __LINE__, __FILE__)
static void _T_string(char* expression, char* expected, char* actual, int line, char *file) {
  T_count(expression);
  if(actual==NULL || strcmp(expected, actual)) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %s\n", expected);
    fprintf(stderr, "   actual  : %s\n", actual);
    T_print_location(line, file);
  }
}

/*
  Description   : Tests boolean values.
  Parameter     :
      expected  : Expected value.
      actual    : Actual value.
  Example       :
    T_boolean(1, 0);
*/
#define T_boolean(expected, actual) _T_boolean(#actual, (expected), (actual), __LINE__, __FILE__)
#define T_is_true(actual) _T_boolean(#actual, 1, (actual), __LINE__, __FILE__)
static void _T_boolean(char* expression, int expected, int actual, int line, char *file) {
  T_count(expression);
  if(!(expected && actual)) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %s\n", expected ? "true" : "false");
    fprintf(stderr, "   actual  : %s\n", actual ? "true" : "false");
    T_print_location(line, file);
  }
}

/*
  Description   : Tests integer values.
  Parameter     :
      expected  : Expected value.
      actual    : Actual value.
  Example       :
    T_int(11, 234);
*/
#define T_int(expected, actual) _T_int(#actual, (expected), (actual), __LINE__, __FILE__)
static void _T_int(char* expression, int expected, int actual, int line, char *file) {
  T_count(expression);
  if(expected != actual) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %d\n", expected );
    fprintf(stderr, "   actual  : %d\n", actual);
    T_print_location(line, file);
  }
}

/*
  Description   : Tests char values.
  Parameter     :
      expected  : Expected value.
      actual    : Actual value.
  Example       :
    T_char('a', 'c');
*/
#define T_char(expected, actual) _T_char(#actual, (expected), (actual), __LINE__, __FILE__)
static void _T_char(char* expression, char expected, char actual, int line, char *file) {
  T_count(expression);
  if(expected != actual) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %c\n", expected );
    fprintf(stderr, "   actual  : %c\n", actual);
    T_print_location(line, file);
  }
}

/*
  Description   : Tests boolean values.
  Parameter     :
      expected  : Expected value.
      actual    : Actual value.
      esp       : Permitted difference between the two values.
  Example       :
    T_double(1.00, 1.01, 0.01);
*/
#define T_double(expected, actual, eps) _T_double(#actual, (expected), (actual), eps, __LINE__, __FILE__)
static void _T_double(char* expression, double expected, double actual, double eps, int line, char *file) {
  T_count(expression);
  if(fabs(expected-actual) > eps) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %lf\n", expected );
    fprintf(stderr, "   actual  : %lf\n", actual);
    T_print_location(line, file);
  }
}

/* ------------------------- String Functions -------------------------- */

/*
  Description   : Returns a time & date string according to the specified
                  format.
  Parameter     :
    format      : e.g. %b %d, %Y; %H:%M:%S   (see time.h)
  Return Values :
    function    : String with time & date.
  Example       :
    STR_time(""); -> Jan 10, 1987; 17:55:55
*/
static char* STR_time(char* format) {
  static char timestr[100];
  time_t now = time(NULL);
  strftime(timestr,100,format, localtime(&now));
  return(timestr);
}

/*
  Description   : Creates a dynamically allocated copy of the given string.
  Parameter     :
    str         : String to copy.
  Global Var.   :
  Return Values :
    function    : Copy of the string.
  Example       :
    char* str = STR_copy("test");  -> "test"
    free(str);
*/
static char* STR_copy(char* str) {
  char* copy = (char*)mymalloc(sizeof(char)*(strlen(str)+1));
  strcpy(copy, str);
  return(copy);
}

/*
  Description   : Appends a string to a dynamically allocated string.
  Parameter     :
    str         : Address of string to extend.
    append      : String to append.
  Return Values :
    function    : Returns the new string or NULL if there is insufficent memory.
    str         : Updates the content of the string pointer
  Example       :
    char *str = (char*)M_malloc(20);
    strcpy(str, "blue");
    STR_append(&str, " and");   ->  "blue and"
    STR_append(&str, " red");   ->  "blue and red"
    M_free(str);
*/
static char *STR_append(char **str, char* append) {
  char *newstr = (char *)mymalloc(sizeof(char)*(strlen(*str)+strlen(append)+1));
  if(newstr) {
    strcpy(newstr, *str);
    strcat(newstr, append);
    myfree(*str);
    *str = newstr;
  }
  return newstr;
}

/*
  Description   : Tests the functions of the module.
*/
static void STR_test() {
  T_start();
  { /* Test STR_copy */
    char* str = STR_copy("test");
    T_string("test", str);
    myfree(str);
  }
  { /* Test STR_append */
    char *str = (char*)mymalloc(20);
    strcpy(str, "blue");
    STR_append(&str, " and");
    T_string("blue and", str);
    STR_append(&str, " red");
    T_string("blue and red", str);
    myfree(str);

  }
  T_end();
}

/* -------------------------- File Access Variables -------------------------- */
static size_t F_counter = 0;

/* ------------------------- File Access Functions -------------------------- */

/*
  Description   : Opens a file. Alway use the macro.
  Parameter     :
    name        : Name/path of the file.
    type        : File type, e.g. "r"
  Return Values :
    function    : Returns a file handle or prints out an error message and
                  return NULL if the file couldn't be opened.
  Example       :
    FILE *f = F_open("mytext.txt","r");
    F_close(f);
*/
#define F_open(name, type) _F_open((name),(type), __LINE__, __FILE__)
static FILE* _F_open(const char *name, const char *type, int line, const char *file) {
  FILE *fp = fopen(name, type);
  if(fp == NULL) {
    fprintf(stderr,"Cannot open file '%s'\n(line: %d, file: %s)\n", name, line, file);
    return(NULL);
  }
  F_counter++;
  return(fp);
}

/*
  Description   : Closes a file. Alway use the macro.
  Parameter     :
    fp          : File pointer.
  Example       :
    FILE *f = F_open("mytext.txt","r");
    F_close(f);
*/
#define F_close(fp) _F_close((fp), __LINE__, __FILE__)
static void _F_close(FILE *fp, int line, const char *file) {
  if(fp != NULL) {
    fclose(fp);
  } else {
    fprintf(stderr,"File with NULL handle closed!\n(line: %d, file: %s)\n",line, file);
  }
  F_counter--;
}

/*
  Description   : Checks if all files that have been opened were closed
                  as well. Prints out an error message if not all files
                  were closed.
  Global Var.   :
    E_counter   : Counter for open files.

  Return Values :
    function    : TRUE: all files are closed
                  FALSE: not all files are closed.
  Example       :
    FILE *f = F_open("mytext.txt","r");
    F_check();  -> 0
    F_close(f);
    F_check();  -> 1
*/
static int F_check() {
  if(F_counter != 0) {
    fprintf(stderr, "\nNo all files or too many were closed!");
  }
  return(1);
}

/*
  Description   : Tests the functions of the module.
*/
static void F_test() {
  T_start();
  {
    FILE *fp = F_open("test.test", "w");
    F_close(fp);
    T_is_true(F_check());
  }
  {
    FILE *fp = F_open("test.test", "r");
    F_close(fp);
    T_is_true(F_check());
  }
  T_end();
}


/* ------------------------- Error Functions -------------------------- */

/*
  Description   : Prints the current file and line number to stderr.
  Parameter     :
    file        : File name.
    line        : Line number.
  Example       :
    E_position(__FILE__,__LINE__);
*/
static void E_position(char* file, int line) {
  fprintf(stderr, "\nError in: %s\nLine: %d\n", file, line);
}

/*
  Description   : Prints out an error message to stderr.


  Parameters    :
    format      : Format string like printf.
    ...         : arguments described in the format string.

  Example       :
    int errno;
    E_error("This the error number %d\n", errno);
*/
static void E_error(char* format, ...) {
  va_list argptr;

  va_start(argptr, format);
    vfprintf(stderr, format, argptr);
  va_end(argptr);
}

/*
  Description   : Prints out file name and line number for a
                  system error to stderr.
                  System errors are errors in the usage of code
                  and should not be used to signal input errors
                  of the user. For that purpose use E_error().
                  The function stops the execution of the application
                  and exits with error code -1.

  Parameters    :
    format      : Format string like printf.
    ...         : arguments described in the format string.

  Example       :
    int errlevel;
    E_system("This a system error. Error level %d", errlevel);
*/
#define E_system  E_position(__FILE__,__LINE__) , _E_system
static void _E_system(char* format, ...) {
  va_list argptr;

  fprintf(stderr, "\nSYSTEM ERROR:\n");
  va_start(argptr, format);
    vfprintf(stderr, format, argptr);
  va_end(argptr);
  exit(-1);
}

/*
  Description   : Tests the functions of the module.
*/
static void E_test() {
  T_start();
  T_end();
}

/* ----------------------- Logo Params -----------------------------

  Module name   : logoparam.c
  Module prefix : LP_

  Description: Describes the parameters of logo. Two types of parameters
    are distinguished. General parameters which concern the entire logo/diagram
    and line parameters which describe properties of a specific logo line.

    General parameters are organized as two arrays of strings
    that contain the parameters names (as they are used within the
    EPS template file) and the parameter values.

    Line parameters are organized in an array of structs.

------------------------------------------------------------------------ */

/*
  Description   : Getter for as string with color definitions.
  Parameter     :
  Return Values :
    params      : String with color definitions.
  Example       :
    LP_colordef();
*/
static char* LP_colordef() {
  char* colordef =
    "/black [0 0 0] def\n"
    "/red [0.8 0 0] def\n"
    "/green [0 0.5 0] def\n"
    "/blue [0 0 0.8] def\n"
    "/yellow [1 1 0] def\n"
    "/purple [0.8 0 0.8] def\n"
    "/magenta [1.0 0 1.0] def\n"
    "/cyan [0 1.0 1.0] def\n"
    "/pink [1.0 0.8 0.8] def\n"
    "/turquoise [0.2 0.9 0.8] def\n"
    "/orange [1 0.7 0] def\n"
    "/lightred [0.8 0.56 0.56] def\n"
    "/lightgreen [0.35 0.5 0.35] def\n"
    "/lightblue [0.56 0.56 0.8] def\n"
    "/lightyellow [1 1 0.71] def\n"
    "/lightpurple [0.8 0.56 0.8] def\n"
    "/lightmagenta [1.0 0.7 1.0] def\n"
    "/lightcyan [0.7 1.0 1.0] def\n"
    "/lightpink [1.0 0.9 0.9] def\n"
    "/lightturquoise [0.81 0.9 0.89] def\n"
    "/lightorange [1 0.91 0.7] def\n";
  return(colordef);
}

/*
  Description   : Getter for as string with a color dictionary for DNA symbols.
  Parameter     :
  Return Values :
    params      : String with a color dictionary.
  Example       :
    LP_DNAcolordict();
*/
static char* LP_DNAcolordict() {
  char* colordict =
    "/fullColourDict <<\n"
    " (G)  orange\n"
    " (T)  green\n"
    " (C)  blue\n"
    " (A)  red\n"
    " (U)  green\n"
    ">> def\n"
    "/mutedColourDict <<\n"
    " (G)  lightorange\n"
    " (T)  lightgreen\n"
    " (C)  lightblue\n"
    " (A)  lightred\n"
    " (U)  lightgreen\n"
    ">> def\n"
    "/colorDict fullColourDict def\n";
  return(colordict);
}

/*
  Description   : Getter for as string with a color dictionary for amino acid
                  symbols.
  Parameter     :
  Return Values :
    params      : String with a color dictionary.
  Example       :
    LP_AAcolordict();
*/
static char* LP_AAcolordict() {
  char* colordict =
    "/fullColourDict <<\n"
    " (A)  blue\n"
    " (C)  blue\n"
    " (F)  blue\n"
    " (I)  blue\n"
    " (L)  blue\n"
    " (V)  blue\n"
    " (W)  blue\n"
    " (M)  blue\n"
    " (N)  green\n"
    " (Q)  green\n"
    " (S)  green\n"
    " (T)  green\n"
    " (D)  magenta\n"
    " (E)  magenta\n"
    " (K)  red\n"
    " (R)  red\n"
    " (H)  pink\n"
    " (G)  orange\n"
    " (P)  yellow\n"
    " (Y)  turquoise\n"
    ">> def\n"
    "/mutedColourDict <<\n"
    " (A)  lightblue\n"
    " (C)  lightblue\n"
    " (F)  lightblue\n"
    " (I)  lightblue\n"
    " (L)  lightblue\n"
    " (V)  lightblue\n"
    " (W)  lightblue\n"
    " (M)  lightblue\n"
    " (N)  lightgreen\n"
    " (Q)  lightgreen\n"
    " (S)  lightgreen\n"
    " (T)  lightgreen\n"
    " (D)  lightmagenta\n"
    " (E)  lightmagenta\n"
    " (K)  lightred\n"
    " (R)  lightred\n"
    " (H)  lightpink\n"
    " (G)  lightorange\n"
    " (P)  lightyellow\n"
    " (Y)  lightturquoise\n"
    ">> def\n"
    "/colorDict fullColourDict def\n";
  return(colordict);
}

/*
  Description   : Initializes a parameter. Note that the parameter name and
                  value are copied.
  Parameter     :
    params      : Parameter set.
    index       : Index of the parameter to init.
    name        : Parameter name.
    value       : Parameter value.
  Example       :
    LOP_PARAMS_T* params = LP_create();
      LP_init(params, 0, "TICBITS", "3.14");
    LP_free(params);
*/
static void LP_init(LP_PARAMS_T* params, int index, char* name, char *value) {
  assert(index < params->p_num);
  params->names[index]  = STR_copy(name);
  params->values[index] = STR_copy(value);
}

/*
  Description   : Initializes the entire set of parameters with default values.
                The following parametes are initialized:

                $CREATOR : Description string of output creator        
                $CREATIONDATE : Date of creation  
                $LOGOTYPE : Type of logo: NN, NA       
                $LOGOHEIGHT : Hight in cm    
                $LOGOWIDTH  : Width in cm    
                $FONTSIZE   : Font size for labels    
                $TITLEFONTSIZE : Font size for title 
                $SMALLFONTSIZE  : Font size for fineprint
                $TOPMARGIN  : Top margin in cm    
                $BOTTOMMARGIN : Bottom margin in cm  
                $FINEPRINT : Fine print, any text you like     
                $YAXIS     : Toggles y-axis: "true" or "false"     
                $YAXISLABEL  : Label for y-axis   
                $XAXISLABEL  : Label for x-axis   
                $TITLE : Label for title         
                $SSC : Toggles small sample correction : "true" or "false"
                $ERRBAR : Toggles error bars:  "true" or "false"        
                $ERRORBARFRACTION : Length of error bars [0..1]
                $SHOWINGBOX : Toggles box around logo letters:  "true" or "false"    
                $BARBITS : Max. Bits on y-axis (e.g. "2.0" or "4.3.")        
                $TICBITS : Tics on y-axis       
                $COLORDEF : Colordefintion table (only EPS)      
                $COLORDICT : Color dictionary (only EPS)     
                $SHOWENDS : Toggles end descr. of x-axis:  "true" or "false"     
                $NUMBERING  : Toggles numbering of x-axis:  "true" or "false"    
                $OUTLINE : Toggles outlining of logo letters:  "true" or "false"        
                $CHARSPERLINE : Letter stacks per line. Don't touch this.   
                $BOUNDINGHEIGHT : Bounding box around logo. Don't touch this.
                $BOUNDINGWIDTH  : Bounding box around logo. Don't touch this.
                $LOGOLINEHEIGHT : Hight of a logo line. Don't touch this.
                $DATA  : Letter stack data. Don't touch this.         
                $FORMAT : EPS or SVG        
    
  Parameter     :
    params      : Parameter set.
  Return Values :
    params      : Parameter set will be modified.
  Example       :
    LP_init_all(params);
*/  
static void LP_init_all(LP_PARAMS_T* params) {
  int n = 0;
  /* CAVEAT: Increase number of parameters in LP_create()
     when adding parameters to the following list and also
     adapt the assert statement at the end of the list. */
  LP_init(params, n++, "$CREATOR",             "Ceqlogo");
  LP_init(params, n++, "$CREATIONDATE",        STR_time("%d.%m.%y %H:%M:%S"));
  LP_init(params, n++, "$LOGOTYPE",            "NA");              /* NA, AA */
  LP_init(params, n++, "$LOGOHEIGHT",          "20");              /* in cm */
  LP_init(params, n++, "$LOGOWIDTH",           "20");              /* in cm */
  LP_init(params, n++, "$FONTSIZE",            "12");              /* in pts */
  LP_init(params, n++, "$TITLEFONTSIZE",       "12");              /* in pts */
  LP_init(params, n++, "$SMALLFONTSIZE",       "6");               /* in pts */
  LP_init(params, n++, "$TOPMARGIN",           "0.9");             /* in cm */
  LP_init(params, n++, "$BOTTOMMARGIN",        "0.9");             /* in cm */
  LP_init(params, n++, "$FINEPRINT",           STR_time("CEQLOGO %d.%m.%y %H:%M"));
  LP_init(params, n++, "$YAXIS",               "true");
  LP_init(params, n++, "$YAXISLABEL",          "bits");
  LP_init(params, n++, "$XAXISLABEL",          "Position");
  LP_init(params, n++, "$TITLE",               "Logo");
  LP_init(params, n++, "$SSC",                 "true");
  LP_init(params, n++, "$ERRBAR",              "true");             /* curr. only EPS */
  LP_init(params, n++, "$ERRORBARFRACTION",    "1.0");              /* curr. only EPS */
  LP_init(params, n++, "$SHOWINGBOX",          "false");
  LP_init(params, n++, "$BARBITS",             "4.3");              /* 2.0, 4.3 */
  LP_init(params, n++, "$TICBITS",             "1");                /* curr. only EPS */
  LP_init(params, n++, "$COLORDEF",            LP_colordef());      /* only EPS */
  LP_init(params, n++, "$COLORDICT",           LP_DNAcolordict());  /* only EPS */
  LP_init(params, n++, "$SHOWENDS",            "false");            /* curr. only EPS */
  LP_init(params, n++, "$NUMBERING",           "true");             /* x-axis numbering */
  LP_init(params, n++, "$OUTLINE",             "false");            /* letters outlined */
  LP_init(params, n++, "$CHARSPERLINE",        "");                 /* calculated */
  LP_init(params, n++, "$BOUNDINGHEIGHT",      "");                 /* calculated */
  LP_init(params, n++, "$BOUNDINGWIDTH",       "");                 /* calculated */
  LP_init(params, n++, "$LOGOLINEHEIGHT",      "");                 /* calculated */
  LP_init(params, n++, "$DATA",                "");                 /* calculated, stack data */
  LP_init(params, n++, "$FORMAT",              "EPS");              /* output format EPS,SVG */
  params->is_reversecomp = FALSE;                                   /* initilize reverse complement to false,
                                                                       this is only really used for the
                                                                       command line version */
  assert(n == params->p_num);  /* last index must match param. number! See LP_create() */
}

/*
  Description   : Creates a and inits the parameter set.
  Return Values :
    function    : Pointer to the created parameter set. Must be freed!
  Example       :
    LP_PARAMS_T* params = LP_create();
    LP_free(params);
*/
static LP_PARAMS_T* LP_create() {
  LP_PARAMS_T* params = (LP_PARAMS_T*)mymalloc(sizeof(LP_PARAMS_T));

  params->initialized   = 0;
  params->is_nucleotide = 1;
  params->is_reversecomp = 0;

  params->p_num         = 32;
  params->names         = (char**)mymalloc(sizeof(char*)*params->p_num);
  params->values        = (char**)mymalloc(sizeof(char*)*params->p_num);

  params->l_num         = 0;
  params->lines         = NULL;

  LP_init_all(params);

  return params;
}

/*.......................................................................*/

/*
  Description   : Frees a parameter set.
  Parameter     :
    params      : Parameter set to free.
  Example       :
    LP_PARAMS_T* params = LP_create();
    LP_free(params);
*/
static void LP_free(LP_PARAMS_T* params) {
  int i;

  /* free all parameter names and values */
  for(i=0; i<params->p_num; i++) {
    myfree(params->names[i]);
    myfree(params->values[i]);
  }
  params->p_num = 0;

  /* free all logo line specific parameters */
  for(i=0; i<params->l_num; i++) {
    LP_LINE_T line = params->lines[i];
    free_matrix(line.mat);
    myfree(line.label);
  }
  params->l_num = 0;

  myfree(params->names);
  myfree(params->values);
  myfree(params->lines);
  myfree(params);
}

/*
  Description   : Getter for the parameters of a logo line.
  Parameter     :
    params      : Parameter set.
    line        : line number.

  Return Values :
    function    : Returns the address of the parameter block for the specified
                  logo line.
  Example       :
    LP_PARAMS_T* params = LP_create();
      LP_LINE_T* line = LP_get_line(params, 1);
    LP_free(params);
*/
static LP_LINE_T* LP_get_line(LP_PARAMS_T* params, int line) {
  if(line >= params->l_num)
    E_system("Invalid line number %d!\n", line);
  return(&(params->lines[line]));
}

/*.......................................................................*/

/*
  Description   : Getter for the parameters of the last logo line.
  Parameter     :
    params      : Parameter set.

  Return Values :
    function    : Returns the address of the parameter block for the last
                  logo line.
  Example       :
    LP_PARAMS_T* params = LP_create();
      LP_LINE_T* line = LP_get_lastline(params);
    LP_free(params);
*/
static LP_LINE_T* LP_get_lastline(LP_PARAMS_T* params) {
  return(LP_get_line(params,params->l_num-1));
}

/*
  Description   : Adds an additional line to the logo.

  Parameter     :
    params      : Parameter set.
    mat         : PWM. The number of matrix columns must be greater than or equal
                  to the size of the alphabet.
    snum        : Number of samples the PWM was derived from. Can be 0 and is
                  only used to calc. a small sample correction and error bars.
    ltrim       : Number of positions from the left to display trimmed.
    rtrim       : Number of positions from the right to display trimmed.
    alphabet    : Alphabet used by the PWM.
                  Must match with the type of the logo (see EPS_init()).
    shift       : Shifting of the logo. Can be negative.
    label       : label for the logo line. Can be NULL.

  Return Values :
    params      : Some parameters of the set will be modified.

  Example       :
    LP_PARAMS_T* params = LP_create();
      LP_add_line(params, mat1, 0, 0, 0, "ACTG", 0, NULL);
      LP_add_line(params, mat2, 0, 0, 0, "ACTG", 0, "Query");
      LP_add_line(params, mat3, 0, 0, 0, "ACTG", 1, "Target");
    LP_free(params);
*/
static void LP_add_line(LP_PARAMS_T* params, MATRIX_T* mat, int snum, int ltrim, 
        int rtrim, ALPH_T alphabet, int shift, char* label) {
  if(!params->initialized)
    E_system("Parameter set is not initialized!\n");
  if((alphabet == PROTEIN_ALPH && params->is_nucleotide) ||
     (alphabet == DNA_ALPH && !params->is_nucleotide))
    E_system("Alphabet and logo type (DNA,RNA,AA) do not match!\n");
  if(alph_size(alphabet, ALPH_SIZE) > mat->num_cols)
    E_system("Alphabet size and matrix dimensions do not match!\n");

  /* add an empty line */
  params->l_num++;
  Resize(params->lines, params->l_num, LP_LINE_T);
  //params->lines = (LP_LINE_T*)myrealloc(params->lines,
  //                                      sizeof(LP_LINE_T)*params->l_num);

  /* fill the added line */
  LP_LINE_T* line = LP_get_lastline(params);
  line->mat       = duplicate_matrix(mat);
  line->snum      = snum;
  line->ltrim     = ltrim;
  line->rtrim     = rtrim;
  line->shift     = shift;
  line->alphabet  = alphabet;
  line->label     = label==NULL ? NULL : STR_copy(label);
}

/*
  Description   : Determines the maximum value length.
  Parameter     :
    params      : Parameter set.
  Example       :
    LP_PARAMS_T* params = LP_create();
      size_t maxlen = LP_max_valuelen(params);
    LP_free(params);
*/
static size_t LP_max_valuelen(LP_PARAMS_T* params) {
  int maxlen = 0;
  int i;
  for(i=0; i<params->p_num; i++) {
    int len = strlen(params->values[i]);
    if(len > maxlen)
      maxlen = len;
  }
  return(maxlen);
}

/*
  Description   : Getter for the array index of a parameter.
  Parameter     :
    params      : Parameter set.
    name        : Parameter name.
  Return Values :
    function    : index of the parameter or -1 if the no parameter with
                  such a name exists.
  See           : See LP_init_all() for parameter names.
  Example       :
    LP_PARAMS_T* params = LP_create();
      int index = LP_get_index(params, "$TICBITS");
    LP_free(params);
*/
static int LP_get_index(LP_PARAMS_T* params, char* name) {
  int i;
  for(i=0; i<params->p_num; i++)
    if(!strcmp(name, params->names[i]))
      return(i);
  return(-1);
}

/*
  Description   : Getter for the value of a parameter.
                  For a list of supported parameters see function
                  LP_init_all() in logoparam.c
  Parameter     :
    params      : Parameter set.
    name        : Parameter name.
  Return Values :
    function    : Value of the parameter or null if the no parameter with
                  such a name exists.
  Example       :
    LP_PARAMS_T* params = LP_create();
      char* value = LP_get_value(params, "$TICBITS");
    LP_free(params);
*/
static char* LP_get_value(LP_PARAMS_T* params, char* name) {
  int index = LP_get_index(params, name);
  return index<0 ? NULL : params->values[index];
}

/*
  Description   : Getter for the integer value of a parameter.
                  For a list of supported parameters see function
                  LP_init_all() in logoparam.c
  Parameter     :
    params      : Parameter set.
    name        : Parameter name.
  Return Values :
    function    : Integer value of the parameter or 0 if the no parameter with
                  such a name exists.
  Example       :
    LP_PARAMS_T* params = LP_create();
      int value = LP_get_intvalue(params, "$TICBITS");
    LP_free(params);
*/
static int LP_get_intvalue(LP_PARAMS_T* params, char* name) {
  char* value = LP_get_value(params,name);
  return value==NULL ? 0 : atoi(value);
}

/*
  Description   : Getter for the double value of a parameter.
                  For a list of supported parameters see function
                  LP_init_all() in logoparam.c
  Parameter     :
    params      : Parameter set.
    name        : Parameter name.
  Return Values :
    function    : Double value of the parameter or 0 if the no parameter with
                  such a name exists.
  Example       :
    LP_PARAMS_T* params = LP_create();
      double value = LP_get_doublevalue(params, "$TICBITS");
    LP_free(params);
*/
static double LP_get_doublevalue(LP_PARAMS_T* params, char* name) {
  char* value = LP_get_value(params,name);
  return value==NULL ? 0.0 : atof(value);
}

/*
  Description   : Setter for a parameter value. Note that the new parameter
                  value is copied.
                  For a list of supported parameters see function
                  LP_init_all() in logoparam.c
  Parameter     :
    params      : Parameter set.
    name        : Parameter name.
    value       : New value of the parameter.

  Return Values :
    params      : Parameter value in parameter set is changed.
  Example       :
    LP_PARAMS_T* params = LP_create();
      LP_set_value(params, "$TITLE", "My Title");
    LP_free(params);

*/
static void LP_set_value(LP_PARAMS_T* params, char* name, char *value) {
  int index = LP_get_index(params, name);
  if(index < 0)
    E_system("Invalid parameter name: %s", name);
  else {
    myfree(params->values[index]);
    params->values[index] = STR_copy(value);
  }
}

/*
  Description   : Setter for an integer parameter value.
                  For a list of supported parameters see function
                  LP_init_all() in logoparam.c
  Parameter     :
    params      : Parameter set.
    name        : Parameter name.
    value       : New value of the parameter.

  Return Values :
    params      : Parameter value in parameter set is changed.
  Example       :
    LP_PARAMS_T* params = LP_create();
      LP_set_intvalue(params, "$CHARSPERLINE", 12);
    LP_free(params);
*/
static void LP_set_intvalue(LP_PARAMS_T* params, char* name, int value) {
  char strval[50];
  sprintf(strval, "%d", value);
  LP_set_value(params, name, strval);
}

/*
  Description   : Setter for a double parameter value.
                  For a list of supported parameters see function
                  LP_init_all() in logoparam.c
  Parameter     :
    params      : Parameter set.
    name        : Parameter name.
    value       : New value of the parameter.

  Return Values :
    params      : Parameter value in parameter set is changed.
  Example       :
    LP_PARAMS_T* params = LP_create();
      LP_set_doublevalue(params, "$ERRORBARFRACTION", 0.95);
    LP_free(params);
*/
static void LP_set_doublevalue(LP_PARAMS_T* params, char* name, double value) {
  char strval[50];
  sprintf(strval, "%g", value);
  LP_set_value(params, name, strval);
}

/*
  Description   : Corrects the shift factors for logos to become non-negative.
  Parameter     :
    params      : Parameter set.

  Return Values :
    params      : Shift factors are adjusted if necessary.
  Example       :
    LP_PARAMS_T* params = LP_create();
      LP_correct_shift(params);
    LP_free(params);
*/
static void LP_correct_shift(LP_PARAMS_T* params) {
  int i;
  int min = 0;

  /* find minimum shift smaller than zero */
  for(i=0; i<params->l_num; i++)
    if(params->lines[i].shift < min)
      min = params->lines[i].shift;

  /* adjust all shift factors to become positive */
  for(i=0; i<params->l_num; i++)
    params->lines[i].shift -= min;
}

/*
  Description   : Gets an option from the command line.
                  If an option starts with hyphen and the following
                  argument of the command line does not, it is assumed
                  that this argument is the value of the option.
                  If an option starts with hyphen and the following
                  argument of the command line also starts with a hyphen,
                  the option itself is returned.
  Parameter     :
    option      : The option to get.
    argc        : Number of arguments within the command line.
    argv        : An array that contains the arguments of the command line.
  Return Values :
    function    : Returns the option, the value of the option or NULL if
                  no such option exists.
  Example       :
    char* value = LP_get_option("-f", argc, argv);
*/
static char *LP_get_option(char *option, int argc, char* argv[]) {
  int i;
  for(i=0; i<argc; i++) {
    if(!strcmp(option, argv[i])) {
      if(i<argc-1 && argv[i][0] == '-' && argv[i+1][0] != '-')
        return argv[i+1];
      return argv[i];
    }
  }
  return NULL;
}

/*
  Description   : Same as LP_get_option() but with a default return value
                  in the case the option is not set.
  Parameter     :
    option      : The option to get.
    def         : Default return value.
    argc        : Number of arguments within the command line.
    argv        : An array that contains the arguments of the command line.
  Return Values :
    function    : Returns the option, the value of the option or default if
                  no such option exists.
  Example       :
    char* value = LP_get_option_default("-o", "output.eps", argc, argv);
*/
static char *LP_get_option_default(char *option, char* def, int argc, char* argv[]) {
  char* value = LP_get_option(option, argc, argv);
  return(value==NULL ? def : value);
}

/*  
  Description   : Translate a command line option into a parameter setting.
                  If the command line option is not set, the corresponding
                  parameter will not be set either.
  Parameter     :
    params      : Parameter set.
    param       : Parameter name in set.
    option      : Name of the option to translate.
    argc        : Number of arguments within the command line.
    argv        : An array that contains the arguments of the command line.
  Return Values :
    params      : Modifies the parameter set or prints an error message.
  Example       :
    LP_PARAMS_T* params = LP_create();
      ...
      LP_translate_option(params, "$TITLE", "-t", argc, argv);
    LP_free(params);

*/
static void LP_translate_option(LP_PARAMS_T* params, char* param,
                                char* option, int argc, char* argv[]) {
  char* value = LP_get_option(option, argc, argv);
  if(value != NULL)
    LP_set_value(params, param, value);
}

/*
  Description   : Translate a command line option that has a set of
                  choices as associated value into a parameter setting.
  Parameter     :
    params      : Parameter set.
    param       : Parameter name in set.
    option      : Name of the option to translate.
    choices     : String with the possible choices.
    argc        : Number of arguments within the command line.
    argv        : An array that contains the arguments of the command line.
  Return Values :
    params      : Modifies the parameter set or prints an error message.
  Example       :
    LP_PARAMS_T* params = LP_create();
      ...
      LP_translate_cmdline(params, "$FORMAT", "-F",
                           "EPS PNG", argc, argv);
    LP_free(params);

*/
static void LP_translate_choices(LP_PARAMS_T* params, char* param,
                                char* option, char *choices,
                                int argc, char* argv[]) {
  char* value = LP_get_option(option, argc, argv);
  if(value != NULL) {
    if(strstr(choices, value) == NULL)
       E_error("Value of option %s is invalid: %s\n", option, value);
    else
      LP_set_value(params, param, value);
  }
}

/*
  Description   : Translate a command line option with an associated
                  numeric value into a parameter setting.
  Parameter     :
    params      : Parameter set.
    param       : Parameter name in set.
    option      : Name of the option to translate.
    min         : Minimum value permitted.
    max         : Maximum value permitted.
    argc        : Number of arguments within the command line.
    argv        : An array that contains the arguments of the command line.
  Return Values :
    params      : Modifies the parameter set or prints an error message.
  Example       :
    LP_PARAMS_T* params = LP_create();
      ...
      LP_translate_cmdline(params, "TICBITS", "-B", 0.0, 10.0, argc, argv);
    LP_free(params);

*/
static void LP_translate_numeric(LP_PARAMS_T* params, char* param,
                                char* option, double min, double max,
                                int argc, char* argv[]) {

  char* value = LP_get_option(option, argc, argv);
  if(value != NULL) {
    double number = atof(value);
    if(number < min  || number > max) {
      char buffer[100];
      sprintf(buffer, "Option %s must be between %g and %g: %s\n",
                       option, min, max, value);
      E_error(buffer);
    }
    else
      LP_set_value(params, param, value);
  }
}

/*
  Description   : Translate a command line option that acts as a boolean
                  switch into a parameter setting.
  Parameter     :
    params      : Parameter set.
    param       : Parameter name in set.
    option      : Name of the option to translate.
    argc        : Number of arguments within the command line.
    argv        : An array that contains the arguments of the command line.
  Return Values :
    params      : Modifies the parameter set or prints an error message.
  Example       :
    LP_PARAMS_T* params = LP_create();
      ...
      LP_translate_cmdline(params, "$OUTLINE", "-O", argc, argv);
    LP_free(params);

*/
static void LP_translate_boolean(LP_PARAMS_T* params, char* param,
                                char* option, int argc, char* argv[]) {
  char* value = LP_get_option(option, argc, argv);
  LP_set_value(params, param, value==NULL ? "false" : "true");
}

/*
  Description   : Translates the arguments of a command line in
                  settings of the logo parameters.
  Parameter     :
    params      : Parameter set.
    argc        : Number of arguments within the command line.
    argv        : An array that contains the arguments of the command line.
  Example       :
    LP_PARAMS_T* params = LP_create();
      char *argv[] = {"-w", "100", "-a"};
      int argc = 3;
      LP_translate_cmdline(params, argc, argv);
    LP_free(params);
*/
static void LP_translate_cmdline(LP_PARAMS_T* params, int argc, char* argv[]) {
  LP_translate_choices(params, "$LOGOTYPE",         "-k", "AA NA", argc, argv);
  LP_translate_numeric(params, "$BARBITS",          "-b", 0.1,  4.3,   argc, argv);
  LP_translate_numeric(params, "$ERRORBARFRACTION", "-e", 0.01, 1.0,   argc, argv);
  LP_translate_numeric(params, "$TICBITS",          "-c", 0.1,  4.3,   argc, argv);
  LP_translate_numeric(params, "$LOGOHEIGHT",       "-h", 0.01, 100.0, argc, argv);
  LP_translate_numeric(params, "$LOGOWIDTH",        "-w", 0.01, 100.0, argc, argv);
  LP_translate_option(params,  "$TITLE",            "-t", argc, argv);
  LP_translate_option(params,  "$FINEPRINT",        "-d", argc, argv);
  LP_translate_option(params,  "$XAXISLABEL",       "-x", argc, argv);
  LP_translate_option(params,  "$YAXISLABEL",       "-y", argc, argv);
  LP_translate_boolean(params, "$SSC",              "-S", argc, argv);
  LP_translate_boolean(params, "$YAXIS",            "-Y", argc, argv);
  LP_translate_boolean(params, "$SHOWENDS",         "-B", argc, argv);
  LP_translate_boolean(params, "$ERRBAR",           "-E", argc, argv);
  LP_translate_boolean(params, "$OUTLINE",          "-O", argc, argv);
  LP_translate_boolean(params, "$NUMBERING",        "-N", argc, argv);
  LP_translate_boolean(params, "$SHOWINGBOX",       "-X", argc, argv);
}

/*
  Description   : Reads an input file line by line, replaces all parameter
                  names by their values and writes the result to the given
                  output file.
  Parameter     :
    params      : Parameter set.
    fin         : Input file.
    fout        : Output file.
    len         : Maximum line length in input file.

  Return Values :
    function    :
  Example       :
    FILE *fin  = F_open("etc/template.eps", "r");
    FILE *fout = F_open(outpath, "w");
    LP_PARAMS_T* params = LP_create();
      LP_file_replace(params, fin, fout, 1000);
    LP_free(params);
    F_close(fin);
    F_close(fout);
*/
static void LP_file_replace(LP_PARAMS_T* params, FILE *fin, FILE *fout, size_t len) {
  char *line = (char*)mymalloc(len*sizeof(char));

  if(fin && fout) {
    while(fgets( line, len, fin ) != NULL ) {   /* Read input lines */
      char name[100];
      char* value;
      char* start = NULL;
      char* end   = NULL;
      char* seg   = line;

      while( (start = strstr(seg, "{$")) != NULL ) {  /* search param. start */
        end = strchr(start,'}');                      /* search param. end */
        if(end == NULL) {
          E_error("Missing bracket after parameter name!\nline=%s\n",line);
          break;
        }
        *start = '\0';                             /* term. line segment */
        *end   = '\0';                             /* term. param. name */
        strcpy(name, start+1);                     /* get param. name */
        value = LP_get_value(params, name);
        if(value == NULL)
          E_system("Invalid parameter in template: %s\n", name+1);
        fputs(seg, fout);                          /* write line segment */
        fputs(value==NULL ? "" : value, fout);     /* write param. value */
        seg = end+1;                               /* jump to next line seg */
      }
      fputs(seg, fout);                            /* write remainder */
    }
  }

  myfree(line);
}

/*
  Description   : Tests the functions of the module.
*/
static void LP_test() {
  T_start();
  {
    LP_PARAMS_T* params = LP_create();
    {
      T_int(-1, LP_get_index(params, "$FOO"));
      T_int(3, LP_get_index(params, "$LOGOHEIGHT"));
    }
    {
      T_is_null(LP_get_value(params, "$FOO"));
      T_string("20", LP_get_value(params, "$LOGOHEIGHT"));
    }
    {
      T_string(LP_DNAcolordict(), LP_get_value(params, "$COLORDICT"));
      T_string(LP_colordef(), LP_get_value(params, "$COLORDEF"));
    }
    {
      LP_set_value(params, "$LOGOHEIGHT", "90");
      T_string("90", LP_get_value(params, "$LOGOHEIGHT"));
    }
    {
      LP_set_intvalue(params, "$LOGOHEIGHT", 70);
      T_string("70", LP_get_value(params, "$LOGOHEIGHT"));
      T_int(70, LP_get_intvalue(params, "$LOGOHEIGHT"));
    }
    {
      LP_set_doublevalue(params, "$ERRORBARFRACTION", 0.07);
      T_string("0.07", LP_get_value(params, "$ERRORBARFRACTION"));
      T_double(0.07, LP_get_doublevalue(params, "$ERRORBARFRACTION"), 0.01);
    }
    LP_free(params);
  }
  {
    char *argv[] = {"-opt1", "val1", "-opt2", "-opt3", "-opt4", "val4"};
    int argc = 6;
    T_is_null(LP_get_option("-opt0", argc, argv));
    T_string("val1", LP_get_option("-opt1", argc, argv));
    T_string("-opt2", LP_get_option("-opt2", argc, argv));
    T_string("-opt3", LP_get_option("-opt3", argc, argv));
    T_string("val4", LP_get_option("-opt4", argc, argv));
  }
  {
    LP_PARAMS_T* params = LP_create();
      char *argv[] = {"-b", "3.14", "-e", "0.2", "-c", "2",
                      "-h", "79", "-w", "95",
                      "-t", "mytitle", "-x", "xlabel", "-y", "ylabel",
                      "-Y", "-B", "-E", "-O", "-N", "-X"};
      int argc =22;
      LP_translate_cmdline(params, argc, argv);
      T_string("3.14", LP_get_value(params, "$BARBITS"));
      T_string("0.2", LP_get_value(params, "$ERRORBARFRACTION"));
      T_string("2", LP_get_value(params, "$TICBITS"));
      T_string("79", LP_get_value(params, "$LOGOHEIGHT"));
      T_string("95", LP_get_value(params, "$LOGOWIDTH"));
      T_string("mytitle", LP_get_value(params, "$TITLE"));
      T_string("xlabel", LP_get_value(params, "$XAXISLABEL"));
      T_string("ylabel", LP_get_value(params, "$YAXISLABEL"));
      T_string("true", LP_get_value(params, "$YAXIS"));
      T_string("true", LP_get_value(params, "$SHOWENDS"));
      T_string("true", LP_get_value(params, "$ERRBAR"));
      T_string("true", LP_get_value(params, "$OUTLINE"));
      T_string("true", LP_get_value(params, "$NUMBERING"));
      T_string("true", LP_get_value(params, "$SHOWINGBOX"));
    LP_free(params);
  }
  /*{
    FILE *fin  = F_open("etc/template.eps", "r");
    FILE *fout = F_open("test.test", "w");
    LP_PARAMS_T* params = LP_create();
      LP_file_replace(params, fin, fout, 1000);
    LP_free(params);
    F_close(fin);
    F_close(fout);
  }*/
  T_end();
}


/* ----------------------- Implementation -----------------------------

  Module name   : lstack.c
  Module prefix : LS_

  Description: Implements a letter stack to generate a logo.
               The stack is calculated on base of a Position Weight Matrix
               (PWM) that contains the probabilites for letters
               (nucleotides, amino acids) within a set of aligned
               sequences.
               The columns of the matrix represent the alphabet
               and the rows the positions within the alignment.
               The letters of the alphabet are assumed to label
               the corresponding columns of the matrix.

               The letter stacks are calculated by the following equations found in
               Schneider and Stephens paper "Sequence Logos: A New Way to Display
               Consensus Sequences":

                 height = f(b,l) * R(l)                            (1)

               where f(b,l) is the frequency of base or amino acid "b" at position
               "l". R(l) is amount of information present at position "l" and can
               be quantified as follows:

                 R(l) for amino acids   = log(20) - (H(l) + e(n))    (2a)
                 R(l) for nucleic acids =    2    - (H(l) + e(n))    (2b)

               where log is taken base 2, H(l) is the uncertainty at position "l",
               and e(n) is the error correction factor for small "n". H(l) is
               computed as follows:

                   H(l) = - (Sum f(b,l) * log[ f(b,l) ])             (3)

               where again, log is taken base 2. f(b,l) is the frequency of base
               "b" at position "l". The sum is taken over all amino acids or
               bases, depending on which the data is.

               Currently, logo.pm uses an approximation for e(n), given by:

                   e(n) = (s-1) / (2 * ln2 * n)                      (4)

               Where s is 4 for nucleotides, 20 for amino acids ; n is the number
               of sequences in the alignment. e(n) also  gives the height of error
               bars.
               The code and the comment above are based on the Perl code from logo.pm
               which is part of weblogo: http://weblogo.berkeley.edu

*/

/* ------------------------- Global Functions -------------------------- */

/*
  Description   : Creates a letter stack data structure.
                  Don't forget to free the letter stack: LS_free().
  Parameter     :
    size        : Size of the letter stack (=alphabet size/number of
                  PWM columns).
  Return Values :
    function    : Returns a letter stack of the specified size.
  Example       :
    LSTACK_T* lstack = LS_create(4);
    LS_free(lstack);
*/
static LSTACK_T* LS_create(size_t size) {
  return( (LSTACK_T*)mymalloc(sizeof(LSTACK_T)*size) );
}

/*.......................................................................*/

/*
  Description   : Frees the letter stack.
  Parameter     :
    lstack      : Letter stack.
  Example       :
    LSTACK_T* lstack = LS_create(4);
    LS_free(lstack);
*/
static void LS_free(LSTACK_T* lstack) {
   myfree(lstack);
}

/*
  Description   : Calculates the max. entropy for the given alphabet size.
  Parameter     :
    asize       : Size of the alphabet.
  Return Values :
    function    : Returns log_2();
  Example       :
    double Hmax = LS_calc_Hmax(4);
*/
static double LS_calc_Hmax(size_t asize) {
  return( log(asize)/log(2.0) );
}

/*
  Description   : Calculates the entropy for a matrix row (= position of
                  the logo).
  Parameter     :
    row         : Matrix row. First row is zero.
    mat         : PWM.
    asize       : Size of the alphabet. The number of matrix columns must be
                  greater than or equal to asize.
  Return Values :
    function    : Returns the entropy for the specified matrix row.
  Example       :
    double H = LS_calc_H(0,mat,4);
*/
static double LS_calc_H(int row, MATRIX_T* mat, size_t asize) {
  int    col;
  double H = 0.0;
  for(col=0; col<asize; col++) {
    double p = get_matrix_cell(row,col,mat);
    if(p > 0.0) H -= p * log(p)/log(2.0);
  }
  return(H);
}

/*
  Description   : Calculate the error correction factor for small numbers
                  of samples (= number of aligned sequences).
  Parameter     :
    n           : Number of samples. Zero is valid - in this case the
                  correction factor is zero as well.
    asize       : Size of the alphabet.
  Return Values :
    function    : Returns the error correction factor.
  Example       :
    double e = LS_calc_e(0,4);
*/
static double LS_calc_e(size_t n, size_t asize) {
  if(n == 0)
    return(0.0);
  return((asize-1) / (2.0*log(2.0)*n));
}

/*
  Description   : Calculate the information content for a matrix row,
                  taking the error correction factor into account.
  Parameter     :
    row         : Matrix row. First row is zero.
    n           : Number of samples. Zero is valid - in this case the
                  correction factor is zero as well.
    mat         : PWM.
    asize       : Size of the alphabet. The number of matrix columns must be
                  greater than or equal to asize.
    ssc         : Use small sample correction
  Return Values :
    function    : Return the information content for a matrix row
                  (= position within the logo).
  Example       :
    double R = LS_calc_R(0,0,mat,4,TRUE);
*/
static double LS_calc_R(int row, size_t n, MATRIX_T* mat, size_t asize,
    BOOLEAN_T ssc) {
  return(LS_calc_Hmax(asize) - 
    (LS_calc_H(row, mat, asize) + (ssc ? LS_calc_e(n, asize) : 0 ))
  );
}

/*
  Description   : Calculates the height of a letter stack within the logo
                  for a specific logo position (=row of the PWM).
  Parameter     :
    row         : Matrix row. First row is zero.
    n           : Number of samples. Zero is valid - in this case the
                  correction factor is zero as well.
    mat         : PWM.
    asize       : Size of the alphabet. The number of matrix columns must be
                  greater than or equal to asize.
    ssc		: use small sample correction
  Return Values :
    function    : Returns the height of the letter stack for a specific
                  logo position.
  Example       :
    double height = LS_calc_height(0,0,mat,4,TRUE);
*/
static double LS_calc_height(int row, int col, size_t n, MATRIX_T* mat, 
    size_t asize, BOOLEAN_T ssc) {
  double p = get_matrix_cell(row, col, mat);
  return(p * LS_calc_R(row, n, mat, asize, ssc) );
}

/*
  Description   : A comparator function to sort the letter stack according
                  to letter size.
  Parameter     :
    lstack1     : Reference to a first stack element.
    lstack2     : Reference to a second stack element.
  Return Values :
    function    : +1 if height of first stack element is greater than
                  height of second stack element, and -1 otherwise.
*/
static int LS_comp(const void *lstack1, const void *lstack2) {
  LSTACK_T* ls1 = (LSTACK_T*)lstack1;
   LSTACK_T* ls2 = (LSTACK_T*)lstack2;
  return( (ls1->height > ls2->height) ? 1 : -1 );
}

/*
  Description   : Fills the letter stack (= calculates the height of
                  stack letters and sorts the stack according to
                  height).
  Parameter     :
    row         : Matrix row. First row is zero.
    n           : Number of samples. Zero is valid - in this case the
                  correction factor is zero as well.
    mat         : PWM.
    alphabet    : String with uppercase alphabet letters (no ambiguity letters).
    lstack      : Letter stack. Must be of appropriate size!
    ssc         : use small sample correction

  Return Values :
      lstack    : The content of the letter stack is filled.
  Example       :
    LSTACK_T* lstack = LS_create(4);
      LS_calc(0,0,mat,"ACTG",lstack);
    LS_free(lstack);

*/
static void LS_calc(int row, size_t n, MATRIX_T* mat, ALPH_T alphabet, 
    LSTACK_T* lstack, BOOLEAN_T ssc) {
  int    col;
  size_t asize = alph_size(alphabet, ALPH_SIZE);

  if(asize > mat->num_cols)
    E_system("Too few matrix columns! Columns=%d, Alphabet=%s\n",mat->num_cols, 
        alph_name(alphabet));

  /* Over all letters of the alphabet */
  for(col=0; col<asize; col++) {
    lstack[col].letter = alph_char(alphabet, col);
    lstack[col].height = LS_calc_height(row,col,n,mat,asize,ssc);
  }

  /* Sort according to height */
  qsort(lstack, asize, sizeof(LSTACK_T), LS_comp);
}

/*
  Description   : Tests the functions of the module.
*/
static void LS_test() {
  T_start();
  ALPH_T alphabet = DNA_ALPH;
  {
    int asize = alph_size(alphabet, ALPH_SIZE);
    MATRIX_T* mat = allocate_matrix(2, asize);
    set_matrix_cell(0,0, 0.1, mat);
    set_matrix_cell(0,1, 0.7, mat);
    set_matrix_cell(0,2, 0.1, mat);
    set_matrix_cell(0,3, 0.1, mat);
    {
      T_double(2.00, LS_calc_Hmax(asize), 0.01);
    }
    {
      T_double(1.35, LS_calc_H(0,mat,asize), 0.01);
    }
    {
      T_double(0.00, LS_calc_e(0,asize), 0.01);
      T_double(0.21, LS_calc_e(10,asize), 0.01);
    }
    {
      T_double(0.64, LS_calc_R(0,0,mat,asize, TRUE), 0.01);
    }
    {
      T_double(0.064, LS_calc_height(0,0,0,mat,asize, TRUE), 0.001);
    }
    free_matrix(mat);
  }
  T_end();
}

/*
  Description   : Getter for a DNA symbol color.
  Parameter     : DNA symbol.
  Return Values :
    function    : Returns a string that describes the color of the given
                  DNA symbol.
  Example       :
    SVG_DNAcolor('A') -> "green"
*/
static char *SVG_DNAcolor(char ch) {
  switch(toupper(ch)) {
    case 'A': return("green");
    case 'C': return("blue");
    case 'T': return("red");
    case 'G': return("orange");
    case 'U': return("red");
  }
  return("black");
}

/*
  Description   : Getter for a Amino Acid symbol color.
  Parameter     : Amino Acid symbol.
  Return Values :
    function    : Returns a string that describes the color of the given
                  Amino Acid symbol.
  Example       :
    SVG_AAcolor('V') -> "green"
*/
static char *SVG_AAcolor(char ch) {
  switch(toupper(ch)) {
    case 'A':
    case 'F':
    case 'I':
    case 'L':
    case 'M':
    case 'V':
    case 'W':
    case 'C': return("blue");
    case 'S':
    case 'T':
    case 'N':
    case 'Q': return("green");
    case 'D':
    case 'E': return("magenta");
    case 'K':
    case 'R': return("red");
    case 'H': return("pink");
    case 'G': return("orange");
    case 'P': return("yellow");
    case 'Y': return("turquoise");
  }
  return("black");
}

/*
  Description   : Initializes the calculation of a logo in SVG format.
                  SVG_exit() must be called later.

  Parameter     :
    params      : Parameter set.
    type        : Type of the logo: NA or AA. (Nuclic Acid, Amino Acid).

  Return Values :
    params      : Some parameters of the set will be modified.

  Example       :
    SVG_init(params, "NC");
     ...
    SVG_exit(params, fout);
*/
static void SVG_init(LP_PARAMS_T* params, char* type) {
  int    is_nucleotide = !strcmp(type, "NA");
  double height        = atof(LP_get_value(params, "$LOGOHEIGHT"));
  double width         = atof(LP_get_value(params, "$LOGOWIDTH"));
  double c             = 72/2.54;   /* conversion cm to pts */

  if(params->initialized)
    E_system("Parameter set is already initialized!\n");
  params->initialized   = 1;
  params->is_nucleotide = is_nucleotide;


  LP_set_value(params,    "$DATA", "");
  LP_set_value(params,    "$LOGOTYPE", type);
  LP_set_value(params,    "$BARBITS", is_nucleotide ? "2.0" : "4.3");
  LP_set_intvalue(params, "$BOUNDINGHEIGHT", (int)(height*c));
  LP_set_intvalue(params, "$BOUNDINGWIDTH", (int)(width*c));
}

/*
  Description   : Adds a PWM and therefore an additional line to the logo.
                  SVG_init() must have been called at some stage.
                  Multiple calls of SVG_add() between the braceing
                  SVG_init() and SVG_exit() calls are possible.

  Parameter     :
    params      : Parameter set.
    mat         : PWM. The number of matrix columns must be greater than or equal
                  to the size of the alphabet.
    snum        : Number of samples the PWM was derived from. Can be 0 and is
                  only used to calc. a small sample correction and error bars.
    ltrim       : Number of positions to display trimmed from the left.
    rtrim       : Number of positions to display trimmed from the right.
    alphabet    : Alphabet used by the PWM.
                  Must match with the type of the logo (see SVG_init()).
    shift       : Shifting of the logo. Can be negative.
    label       : label for the logo line. Can be NULL.

  Return Values :
    params      : Some parameters of the set will be modified.

  Example       :
    SVG_init(params, "NA");
      SVG_add(params, mat1, 0, 0, 0, "ACTG", 0, NULL);
      SVG_add(params, mat2, 0, 0, 0, "ACTG", 0, "label");
      SVG_add(params, mat3, 1, 0, 0, "ACTG", 2, NULL);
    SVG_exit(params, fout);
*/
static void SVG_add(LP_PARAMS_T* params, MATRIX_T* mat, int snum, 
    int ltrim, int rtrim, ALPH_T alphabet, int shift, char* label) {
  LP_add_line(params, mat, snum, ltrim, rtrim, alphabet, shift, label);
}

/*
  Description   : Appends a formatted string to a given string.
                  ATTENTION: The formatted string must not be longer than
                  1000 characters!
  Parameter     :
    str         : Address of the string to extend. Must be dynamically
                  allocated.
    format      : Format string, see printf()
    ...         : Variable argument list.
  Return Values :
    str         : Updates the pointer to the extended string.
  Example       :
    char *str = (char*)mymalloc(20);
    strcpy(str, "var");
    SVG_append(&str, "=%d", 5);   ->  "var=5"
    myfree(str);
*/
static void SVG_append(char**str, char* format, ...) {
  static char buffer[1000];
  va_list argptr;

  va_start(argptr, format);
    vsprintf(buffer, format, argptr);
  va_end(argptr);

  STR_append(str, buffer);
}

/*
  Description   : Write a SVG logo line.
*/
static void SVG_write_line(char**data, LP_PARAMS_T* params, int lnr, double ow, double oh, double w, double h) {
  int        row;
  int        col;
  LP_LINE_T* line     = LP_get_line(params, lnr);
  MATRIX_T*  mat      = line->mat;
  int        shift    = line->shift;
  ALPH_T     alphabet = line->alphabet;
  int        asize    = alph_size(alphabet, ALPH_SIZE);
  int        fs       = LP_get_doublevalue(params, "$FONTSIZE");
  int        num      = !strcmp("true", LP_get_value(params, "$NUMBERING"));
  int        otl      = !strcmp("true", LP_get_value(params, "$OUTLINE"));
  int        box      = !strcmp("true", LP_get_value(params, "$SHOWINGBOX"));
  int        tlen     = fs/2;              /* tic length */
  double     bits     = atof(LP_get_value(params, "$BARBITS"));
  double     ch       = h/bits;            /* cell heigth */
  double     cw       = w/mat->num_rows;   /* cell width */
  double     d        = 1;           /* Distance between letters in pixel */
  double     cf       = 73.0;        /* Letter size correction factor, depends on font */
  BOOLEAN_T  ssc      = !strcmp("true", LP_get_value(params, "$SSC"));

  if(!strcmp("true", LP_get_value(params, "$YAXIS"))) {
    SVG_append(data,
            "<path class=\"axes\" d=\"M%f,%f v%f\"/>\n", ow, oh, h);
    SVG_append(data,
            "<path class=\"axes\" d=\"M%f,%f h%d M%f,%f h%d\"/>\n\n",
             ow, oh, -tlen, ow, oh+h, -tlen);
    SVG_append(data,
            "<text class=\"ylabel\" transform=\"translate(%f,%f) rotate(-90)\" >%s</text>\n",
            ow-2*fs, oh+h/2, LP_get_value(params, "$YAXISLABEL"));
    SVG_append(data,
            "<text class=\"yticlabel\" transform=\"translate(%f,%f)\" >%1.1g</text>\n",
            ow-fs/2, oh+fs/2, bits);
    SVG_append(data,
            "<text class=\"yticlabel\" transform=\"translate(%f,%f)\" >%.1g</text>\n\n",
            ow-tlen, oh+h+fs/2, 0.0);
  }

  LSTACK_T* lstack = LS_create(mat->num_cols);
  {
    /* Over all positions */
    for(row=0; row<mat->num_rows; row++) {
       LS_calc(row,0,mat,alphabet,lstack,ssc);
       double sh = 0;

      /* over all letters */
      for(col=0; col<asize; col++) {
        if(lstack[col].height > 0) {
          char   letter = lstack[col].letter;
          double lh     = ch*lstack[col].height;
          char*  color  = asize==4 ? SVG_DNAcolor(letter) : SVG_AAcolor(letter);
          char*  fill   = otl ? "none" : color;
          char*  stroke = otl ? color : "none";
          SVG_append(data,
              "<text class=\"letter\" transform=\"translate(%f,%f)"
              " scale(%f,%f)\" style=\"fill:%s;stroke:%s\" >%c</text>\n",
              ow+cw/2+cw*(shift+row), oh+h-sh, cw/cf, lh/cf, fill, stroke, letter);
          if(box)  /* boxing is on */
             SVG_append(data,
                 "<rect class=\"boxing\" x=\"%f\" y=\"%f\" width=\"%f\" height=\"%f\"/>\n",
                 ow+cw*(shift+row), oh+h-sh-lh, cw, lh);
          sh += lh+d;
        }
      }

      if(num) {  /* Numbering of x-axis enables */
        SVG_append(data,
            "<text class=\"xticlabel\" transform=\"translate(%f,%f) rotate(-90)\" >%d</text>\n\n",
            ow+cw*(shift+row)+cw/2+fs/2, oh+h+3, row+1);
      }
    }
  }
  LS_free(lstack);
}

/*
  Description   : Writes the logo described by the given parameter set
                  in SVG format to the given output file.
                  SVG_init() and  SVG_add() must have been called beforehand.
  Parameter     :
    params      : Parameter set.
    fout        : File pointer to open output file.

  Example       :
    FILE* fout = F_open("output.eps", "w");
      SVG_init(params, "NA");
        SVG_add(params, mat1, 0, 0, 0, "ACTG", 0, NULL);
      SVG_exit(params, fout);
    F_close(fout);
*/
static void SVG_exit(LP_PARAMS_T* params, FILE *fout) {
  int    lnr;
  char*  template;
  char*  data     = LP_get_value(params, "$DATA");
  double fs       = LP_get_doublevalue(params, "$FONTSIZE");
  double tfs      = LP_get_doublevalue(params, "$TITLEFONTSIZE");
  double h        = LP_get_doublevalue(params, "$LOGOHEIGHT")*20;
  double w        = LP_get_doublevalue(params, "$LOGOWIDTH")*15;
  double tm       = LP_get_doublevalue(params, "$TOPMARGIN")*10;
  double bm       = LP_get_doublevalue(params, "$BOTTOMMARGIN")*10;
  double ow       = fs*3;              /* offset width */
  double oh       = 1.1*tfs+tm;        /* offset height */

  if(!params->l_num)
    E_system("No lines added to the logo!\n");

  SVG_append(&data,
      "<text class=\"title\" transform=\"translate(%f,%f)\" >%s</text>\n\n",
       ow+w/2, oh, LP_get_value(params, "$TITLE"));

  SVG_append(&data,
      "<text class=\"xlabel\" transform=\"translate(%f,%f)\" >%s</text>\n\n",
      ow+w/2, h-oh-2*fs+bm, LP_get_value(params, "$XAXISLABEL"));

  SVG_append(&data,
       "<text class=\"fineprint\" transform=\"translate(%f,%f)\" >%s</text>\n\n",
       ow+w, h-1.1*tfs, LP_get_value(params, "$FINEPRINT"));


  LP_correct_shift(params);
  double lh = (h-tm-bm)/params->l_num;
  for(lnr=0; lnr<params->l_num; lnr++) {         /* Over all logo lines */
    SVG_write_line(&data, params, lnr, ow, oh+lnr*lh, w, lh-fs*2);
  }

  params->values[LP_get_index(params,"$DATA")] = data;

  template = make_path_to_file(get_meme_etc_dir(), TEMPLATE_SVG);
  FILE *fin  = F_open(template, "r");
    LP_file_replace(params, fin, fout, 1000);
  F_close(fin);
  free(template);

  params->initialized = 0;
}

/*
  Description   : Tests the functions of the module.
*/
static void SVG_test() {
  T_start();
  T_end();
}

/*
  Description   : Initializes the calculation of a logo in EPS format.
                  EPS_exit() must be called later.

  Parameter     :
    params      : Parameter set.
    type        : Type of the logo: NA or AA. (Nuclic Acid, Amino Acid).

  Return Values :
    params      : Some parameters of the set will be modified.

  Example       :
    EPS_init(params, "NA");
     ...
    EPS_exit(params, fout);
*/
static void EPS_init(LP_PARAMS_T* params, char* type) {
  int    is_nucleotide = !strcmp(type, "NA");
  char*  color         = is_nucleotide ? LP_DNAcolordict() : LP_AAcolordict();
  double height        = atof(LP_get_value(params, "$LOGOHEIGHT"));
  double width         = atof(LP_get_value(params, "$LOGOWIDTH"));
  double c             = 72/2.54;   /* conversion cm to pts */

  if(params->initialized)
    E_system("Parameter set is already initialized!\n");
  params->initialized   = 1;
  params->is_nucleotide = is_nucleotide;

  LP_set_value(params,    "$DATA", "");
  LP_set_value(params,    "$LOGOTYPE", type);
  LP_set_value(params,    "$COLORDICT", color);
  LP_set_value(params,    "$BARBITS", is_nucleotide ? "2.0" : "4.3");
  LP_set_intvalue(params, "$BOUNDINGHEIGHT", (int)(height*c));
  LP_set_intvalue(params, "$BOUNDINGWIDTH", (int)(width*c));
}

/*
  Description   : Adds a PWM and therefore an additional line to the logo.
                  EPS_init() must have been called at some stage.
                  Multiple calls of EPS_add() between the braceing
                  EPS_init() and EPS_exit() calls are possible.

  Parameter     :
    params      : Parameter set.
    mat         : PWM. The number of matrix columns must be greater than or equal
                  to the size of the alphabet.
    snum        : Number of samples the PWM was derived from. Can be 0 and is
                  only used to calc. a small sample correction and error bars.
    ltrim       : Number of positions to display trimmed from the left.
    rtrim       : Number of positions to display trimmed from the right.
    alphabet    : Alphabet used by the PWM.
                  Must match with the type of the logo (see EPS_init()).
    shift       : Shifting of the logo. Can be negative.
    label       : label for the logo line. Can be NULL.

  Return Values :
    params      : Some parameters of the set will be modified.

  Example       :
    EPS_init(params, "NA");
      EPS_add(params, mat1, 0, 0, 0, "ACTG", 0, NULL);
      EPS_add(params, mat2, 0, 0, 0, "ACTG", 0, "Query");
      EPS_add(params, mat3, 0, 0, 0, "ACTG", 1, "Target");
    EPS_exit(params, fout);
*/
static void EPS_add(LP_PARAMS_T* params, MATRIX_T* mat, int snum, int ltrim, 
             int rtrim, ALPH_T alphabet, int shift, char* label) {
  LP_add_line(params, mat, snum, ltrim, rtrim, alphabet, shift, label);
}

/*
  Description   : Adds a set of motifs to the logo.
                  EPS_init() must have been called at some stage.
                  Multiple calls of EPS_add_motifs() between the braceing
                  EPS_init() and EPS_exit() calls are possible.

  Parameter     :
    params      : Parameter set.
    motifs      : Array with motifs.
    num_motifs  : Number of motifs within the array to add.
    alphabet    : Alphabet used by the PWM.
                  Must match with the type of the logo (see EPS_init()).

  Return Values :
    params      : Some parameters of the set will be modified.

*/
static void EPS_add_motifs(LP_PARAMS_T* params, MOTIF_T* motifs, int num_motifs, ALPH_T alphabet) {
  int i;
  MOTIF_T *motif;
  for(i = 0; i < num_motifs; i++) {
    motif = motif_at(motifs, i);
    EPS_add(params, get_motif_freqs(motif), get_motif_nsites(motif), 
        get_motif_trim_left(motif), get_motif_trim_right(motif), 
        alphabet, 0, get_motif_id(motif));
  }
}

/*
  Description   : Writes the logo described by the given parameter set
                  in EPS format to the given output path.
                  EPS_init() and  EPS_add() must have been called beforehand.
  Parameter     :
    params      : Parameter set.
    fout        : File pointer to open output file.

  Example       :
    FILE* fout = F_open("output.eps", "w");
      EPS_init(params, "NA");
        EPS_add(params, mat, 0, 0, 0, "ACTG", 0, NULL);
      EPS_exit(params, fout);
    F_close(fout);
*/
static void EPS_exit(LP_PARAMS_T* params, FILE *fout) {
  char*  template;
  char   buffer[1000];
  int    lnr;
  char*  data       = LP_get_value(params, "$DATA");
  double height     = LP_get_doublevalue(params, "$LOGOHEIGHT");
  int    ebar       = !strcmp(LP_get_value(params, "$ERRBAR"), "true");
  BOOLEAN_T  ssc    = !strcmp("true", LP_get_value(params, "$SSC"));
  int    maxcharnum = 0;

  if(!params->l_num)
    E_system("No lines added to the logo!\n");

  LP_correct_shift(params);
  for(lnr=0; lnr<params->l_num; lnr++) {         /* Over all logo lines */
    int row, col;
    LP_LINE_T* line  = LP_get_line(params, lnr);
    MATRIX_T*  mat   = line->mat;
    int        asize = alph_size(line->alphabet, ALPH_SIZE);

    LSTACK_T* lstack = LS_create(mat->num_cols);
      STR_append(&data, "\nStartLine\n");
      for(row=0; row<line->shift; row++)                   /* write empty stack for shifting */
        STR_append(&data, "() startstack\nendstack\n\n");
      if (line->ltrim > 0) {
        // mute the colour to indicate trimming
        STR_append(&data, "MuteColour\n");
        sprintf(buffer, "%d DrawTrimBg\n", line->ltrim);
        STR_append(&data, "DrawTrimEdge\n");
        STR_append(&data, buffer);
      }
      for(row=0; row<mat->num_rows; row++) {               /* Over all positions */
        if (row == line->ltrim && row != 0) {
          // enable full colour
          STR_append(&data, "DrawTrimEdge\n");
          STR_append(&data, "RestoreColour\n");
        } else if (row == (mat->num_rows - line->rtrim)) {
          // mute the colour to indicate trimming
          STR_append(&data, "MuteColour\n");
          sprintf(buffer, "%d DrawTrimBg\n", line->rtrim);
          STR_append(&data, buffer);
        }
        sprintf(buffer, "(%d) startstack\n", row+1);
        STR_append(&data, buffer);
        LS_calc(row,line->snum,mat,line->alphabet,lstack,ssc); /* letter sizes in stack */

        for(col=0; col<asize; col++) {                     /* over all letters */
          if(lstack[col].height > 0) {
            sprintf(buffer, " %f (%c) numchar\n", lstack[col].height, lstack[col].letter);
            STR_append(&data, buffer);
          }
        }
        if(ebar) {
          sprintf(buffer, " %f Ibeam\n", LS_calc_e(line->snum, asize));
          STR_append(&data, buffer);
        }
        STR_append(&data, "endstack\n\n");
      }
      if (line->rtrim > 0 || line->ltrim == mat->num_rows) {
        // enable full colour
        STR_append(&data, "RestoreColour\n");
      }
      STR_append(&data, "EndLine\n");
    LS_free(lstack);

    params->values[LP_get_index(params,"$DATA")] = data;
    if(mat->num_rows+line->shift > maxcharnum)
      maxcharnum = mat->num_rows+line->shift;
  }
  LP_set_doublevalue(params, "$LOGOLINEHEIGHT", height/params->l_num);
  LP_set_intvalue(params, "$CHARSPERLINE", maxcharnum);

  template = make_path_to_file(get_meme_etc_dir(), TEMPLATE_EPS);
  FILE *fin  = F_open(template, "r");
    LP_file_replace(params, fin, fout, 1000);
  F_close(fin);
  free(template);

  params->initialized = 0;
}

/*
  Description   : Tests the functions of the module.
*/
static void EPS_test() {
  T_start();
  T_end();
}

/*
  Description   : Initializes the calculation of a logo.
                  CL_exit() must be called to finish the calculation.

  Parameter     :
    params      : Parameter set.
    type        : Type of the logo: NA or AA. (Nuclic Acid, Amino Acid).
    format      : output format: EPS, SVG

  Return Values :
    params      : Some parameters of the set will be modified.

  Example       :
    CL_init(params, "NA", "EPS");
     ...
    CL_exit(params, "logo.eps");
*/
static void CL_init(LP_PARAMS_T* params, char* type, char* format) {
  LP_set_value(params, "$FORMAT", format);
  if(!strcmp(format, "EPS"))
    EPS_init(params, type);
  else if(!strcmp(format, "SVG"))
    SVG_init(params, type);
  else
    E_system("Invalid output format: %s\n", format);
}

/*
  Description   : Adds a motif and therefore an additional line to the logo.
                  CL_init() must have been called before.
                  Multiple calls of CL_add_motifs() between the braceing
                  CL_init() and CL_exit() calls are possible.

  Parameter     :
    params      : Parameter set.
    motif       : Motif to add. The number of matrix columns of the contained
                  PWM must be greater than or equal to the size of the alphabet.
    shift       : Shifting of the logo. Can be negative.
    label       : label for the logo line. Can be NULL.

  Return Values :
    params      : Some parameters of the set will be modified.

  Example       :
    LP_PARAMS_T* params = LP_create();
      CL_init(params, "NA", "EPS");
        CL_add(params, mat1, "ACTG", 0, NULL);
        CL_add(params, mat2, "ACTG", 0, "Query");
        CL_add(params, mat3, "ACTG", 1, "Target");
      CL_exit(params, "logo.eps");
    LP_free(params);
*/
static void CL_add_motif(LP_PARAMS_T* params, MOTIF_T *motif, int shift, char* label) {
  char* format = LP_get_value(params, "$FORMAT");
  assert(params->is_nucleotide || !(params->is_reversecomp));
  if (params->is_reversecomp) reverse_complement_motif(motif);
  if(!strcmp(format, "EPS")) {
    EPS_add(params, get_motif_freqs(motif), get_motif_nsites(motif), 
        get_motif_trim_left(motif), get_motif_trim_right(motif), 
        get_motif_alph(motif), shift, label);
  } else if(!strcmp(format, "SVG")) {
    SVG_add(params, get_motif_freqs(motif), get_motif_nsites(motif), 
        get_motif_trim_left(motif), get_motif_trim_right(motif), 
        get_motif_alph(motif), shift, label);
  } else {
    E_system("Invalid output format: %s\n", format);
  }
}

/*
  Description   : Writes the logo described by the given parameter set
                  to the given output path.
                  CL_init() and  CL_add() must have been called beforehand.
  Parameter     :
    params      : Parameter set.
    outpath     : Path of the output file.
                  Can be NULL, in this case the output is written to stdout.

  Example       :
    CL_init(params, "NA", "EPS");
      CL_add(params, mat, "ACTG", 0, NULL);
    CL_exit(params, "logo.eps");
*/
static void CL_exit(LP_PARAMS_T* params, const char* outpath) {
  FILE* fout   = outpath == NULL ? stdout : F_open(outpath, "w");
  char* format = LP_get_value(params, "$FORMAT");

  if(!strcmp(format, "EPS"))
    EPS_exit(params, fout);
  else if(!strcmp(format, "SVG"))
    SVG_exit(params, fout);
  else
    E_system("Invalid output format: %s\n", format);

  if(fout != stdout)
    F_close(fout);
}

/*
  Description   : A convenience function that creates an EPS and a PNG output
                  file with one or two logos.
                  The function performs a system call to "convert"!
  Parameter     :
    motif1      : First motif. Can be NULL.
    label1      : Label of the first motif (= logo title). Can be NULL.
    motif2      : Second motif. Can be NULL.
    label2      : Label of the second motif (= label for x-axis). Can be NULL.
    errbars     : print error bars if true
    ssc         : use small sample correction if true
    height      : height of logo in cm.; use default if 0
    width       : width of logo in cm.; use default if 0
    shift       : Shift of the first logo relative to the second logo. Can be 0.
    program     : name of program to print in fineprint in lower left 
    path        : Path for the output file WITHOUT an extension.
                  Since an EPS and a PNG file are created, the path should
                  contain only the output folder and the logo name but no
                  file extension. See example.
    make_eps    : make a EPS logo
    make_png    : make a PNG logo
  Global Var.   : Uses GS_PATH 

  Example       :
    CL_create2(motif1, "Motif", NULL, NULL, FALSE, FALSE, 0, "MEME (no SSC)", 
        "myfolder/logo", TRUE, TRUE);
*/
void CL_create2(
  MOTIF_T *motif1, 
  char* label1, 
  MOTIF_T *motif2, 
  char* label2,
  BOOLEAN_T errbars,
  BOOLEAN_T ssc,
  double height, 
  double width, 
  int shift, 
  char* program,
  char* path, 
  BOOLEAN_T make_eps,
  BOOLEAN_T make_png
) 
{
  assert(motif1 != NULL);

  if (!(make_eps || make_png)) return; // nothing to do

  STR_T *eps_path = str_create(0);
  str_appendf(eps_path, "%s.eps", path);

  LP_PARAMS_T* params = LP_create();
  /* see LP_init_all() for more parameters */

  if (label1 != NULL) LP_set_value(params, "$TITLE", label1);
  if (label2 != NULL) LP_set_value(params, "$XAXISLABEL", label2);
  LP_set_value(params, "$ERRBAR", errbars ? "true" : "false");
  LP_set_value(params, "$SSC", ssc ? "true" : "false");
  if (height) LP_set_doublevalue(params, "$LOGOHEIGHT", height);
  if (width) LP_set_doublevalue(params, "$LOGOWIDTH", width);
  // Set the program name and time in the fineprint at bottom of logo
  char *time = STR_time("%d.%m.%y %H:%M");
  char *fineprint = (char*)mymalloc(sizeof(char)*(strlen(program)+strlen(time)+10));
  sprintf(fineprint, "%s %s", program, time);
  LP_set_value(params, "$FINEPRINT", fineprint);
  myfree(fineprint);
    
  // Make the EPS format LOGO
  CL_init(params, (get_motif_alph(motif1) == DNA_ALPH ? "NA" : "AA"), "EPS");
  if (motif1 != NULL) {
    CL_add_motif(params, motif1, shift, label1);
  }
  if (motif2 != NULL) {
    CL_add_motif(params, motif2, 0, label2);
  }
  CL_exit(params, str_internal(eps_path));
  LP_free(params);

  // Create PNG format of LOGO if possible and requested
  if (make_png) eps_to_png(path);

  // Delete the EPS logo if requested
  if (!make_eps) { 
    if (unlink(str_internal(eps_path))) {
      fprintf(stderr, "Warning: failed to delete EPS file after "
          "creating PNG: %s\n", strerror(errno));
    }

  }

  // FIXME: Make the SVG format LOGO
  /*
  if (0) {
    char* svgpath = (char*)mymalloc(sizeof(char)*(strlen(path)+10));
    sprintf(svgpath, "%s.svg", path);
    LP_PARAMS_T* params = LP_create();
    // see LP_init_all() for more parameters 

    if (label1 != NULL) LP_set_value(params, "$TITLE", label1);
    if (label2 != NULL) LP_set_value(params, "$XAXISLABEL", label2);
    LP_set_value(params, "$ERRBAR", errbars ? "true" : "false");
    if (height) LP_set_doublevalue(params, "$LOGOHEIGHT", height);
    if (width) LP_set_doublevalue(params, "$LOGOWIDTH", width);

    CL_init(params, (motif1->alph == DNA_ALPH ? "NA" : "AA"), "SVG");
    if (motif1 != NULL) {
      CL_add_motif(params, motif1, shift, label1);
    }
    if (motif2 != NULL) {
      CL_add_motif(params, motif2, 0,     label2);
    }
    CL_exit(params, svgpath);
    LP_free(params);
    myfree(svgpath);
  }
  */

  str_destroy(eps_path, FALSE);
}

/*
  Description   : A convenience function that creates an EPS and a PNG output
                  file with one logo.
                  The function performs a system call to "gs" (ghostscript)!
  Parameter     :
    motif       : Motif
    errbars     : print error bars if true
    ssc         : use small sample correction if true
    program     : name of program to print in fineprint in lower left 
    path        : Path for the output file WITHOUT an extension.
                  Since an EPS and a PNG file can be created, the path should
                  contain only the output folder and the logo name but no
                  file extension. See example.
    make_eps    : Make a EPS file.
    make_png    : Make a PNG file (will make a temporary EPS).
  Global Var.   : Uses GS_PATH

  Example       :
    CL_create1(motif, FALSE, FALSE, "MEME (no ssc)", "myfolder/logo", TRUE, TRUE);
*/
void CL_create1(
  MOTIF_T *motif, 
  BOOLEAN_T errbars,
  BOOLEAN_T ssc,
  char* program,
  char* path, 
  BOOLEAN_T make_eps,
  BOOLEAN_T make_png
) 
{
  double width, height;
  height = LOGOHEIGHT;
  width = get_motif_length(motif) + 2;
  if (width > MAXLOGOWIDTH) width = MAXLOGOWIDTH;
  CL_create2(motif, "", NULL, "", errbars, ssc, height, width, 0, program, path,
      make_eps, make_png);
}

/*
  Description   : Tests the functions of the module.
*/
static void CL_test() {
  T_start();
    T_is_true(F_check());
  T_end();
}

/*
  Description   : Runs all unit tests of the software.
                  Prints out the results on stdout.
  Parameter     :
    argc        : Number of command line arguments.
    argv        : Array with arguments.

  Example       :
    CL_run_test();
*/
static void CL_run_test(int argc, char* argv[]) {
  char* verbose = LP_get_option_default("-test", "1", argc,argv);
  T_set_verbose(verbose[0]=='-' ? 1 : atoi(verbose));

  E_test();
  F_test();
  STR_test();
  LP_test();
  LS_test();
  EPS_test();
  SVG_test();
  CL_test();

}

/* ------------------------------ Main --------------------------------- */
#ifdef CL_MAIN

/*
  Description   : Prints the usage information.
  Example       :
    CL_usage();
*/
static void CL_usage() {
  printf(
   "USAGE: ceqlogo -i <filename> [options] \n"
   "  1. Example: Load all motifs within a MEME motif file\n"
   "     ceqlogo -i meme.motifs -o logo.eps -f EPS \n"
   "  2. Example: Load second motif from each of two files and shift the first one\n"
   "     ceqlogo -i2 meme1.motifs -s 2 -i2 meme2.motifs -o logo.eps -f EPS \n"
   "  3. Example: Run a self-test\n"
   "     ceqlogo -test \n"
   "\n"
   "Available options:\n"
   "  -i <input filename>        Loads all motifs within the file. \n"
   "  -i<n> <input filename>     Loads the n-th motif within the file. \n"
   "  -r                         Reverse complement motifs loaded by the next -i. \n"
   "  -s <shift>                 Shift for previously loaded motif (-i). \n"
   "  -b <bar bits>              Number of bits in bar (real # > 0). \n"
   "  -c <tic bits>              Number of bits between tic marks. \n"
   "  -e <error bar fraction>    Fraction of error bar to show (real # > 0). \n"
   "  -f <format>                Format of output (EPS, SVG); default: EPS\n"
   "                             Note: SVG not supported yet. \n"
   "  -h <logo height>           Height of output logo in cm (real # > 0). \n"
   "  -k <kind of data>          AA for amino acid, NA for nucleic acid. \n"
   "  -o <output file>           Output file path. Default is stdout. \n"
   "  -n <sample number>         Number of samples for previously loaded motif (-i).\n"
   "  -t <title label>           Label for title. \n"
   "  -d <fine print>            Descriptive fine print. \n"
   "  -w <logo width>            Width of output logo in cm (real # > 0). \n"
   "  -x <x-axis label>          Label for x-axis. \n"
   "  -y <y-axis label>          Label for y-axis. \n"
   "  -p <pseudocounts>          Pseudocounts for motifs. Default: 0. \n"
   " \n"
   "  -test [<verbose>]          Runs a self-test. All other options are ignored. \n"
   "                             The verbose level [0..3] is optional. \n"
   " \n"
   "Available toggles (all uppercase) \n"
   "  -S       Toggle small sample correction. \n"
   "  -B       Toggle bar ends  \n"
   "  -E       Toggle error bar  \n"
   "  -O       Toggle outlining of characters \n"
   "  -N       Toggle numbering of x-axis  \n"
   "  -X       Toggle boxing of characters  \n"
   "  -Y       Toggle y-axis \n"
  );
}

/*
  Description   : Prints out an error message followed by the usage description
                  and then exits with -1.
  Parameter     :
    format      : Format string like printf.
    ...         : arguments described in the format string.

  Example       :
    int errno;
    CL_error("This the error number %d\n", errno);
*/
static void CL_error(char* format, ...) {
  va_list argptr;

  va_start(argptr, format);
    vfprintf(stderr, format, argptr);
  va_end(argptr);
  fprintf(stderr, "\n\n");
  CL_usage();
  exit(-1);
}

/*
  Description   : Loads motifs from a MEME file and add the contained
                  PWMs to the parameter set.
                  CL_init() and  CL_add() must have been called beforehand.
  Parameter     :
    params      : Parameter set.
    mode        : Loading mode:
                  "-a"  : load all motifs in file
                  "-i"  : load first motif (or use "-i1")
                  "-i2" : load second motif
                  "-i3", ... and so one
    filename    : Name of a MEME file.
    pseudocounts: Pseudo counts when loading frequency matrices within
                  a MEME file. Default value is 1.0

  Return Values :
    params      : The parameter for logo lines will be extended.

  Example       :
    LP_PARAMS_T* params = LP_create();
      CL_init(params, "NA", "EPS");
        CL_load_motifs(params, "-i2", "output.meme", 1.0);
      CL_exit(params, "logo.eps");
    LP_free(params);
*/
static void CL_load_motifs(LP_PARAMS_T* params, char* mode, char *filename, float pseudocounts) {
  int i, index;
  MOTIF_T *motif;
  MREAD_T *mread;

  mread = mread_create(filename, OPEN_MFILE);
  mread_set_pseudocount(mread, pseudocounts);

  /* load all motifs (-1), or load a specific one */
  index = atoi(mode+2)-1;

  i = 0;
  while (mread_has_motif(mread)) {
    motif = mread_next_motif(mread);
    if (index < 0 || index == i) CL_add_motif(params, motif, 0, NULL);
    destroy_motif(motif);
    ++i;
  }
  if (i <= index) CL_error("Invalid motif index: %d\n", index+1);
  mread_destroy(mread);
}

/*
  Description   : Parses the command line parameters and creates the logo.
                  See usage() for options.
  Parameter     :
    argc        : Number of command line arguments.
    argv        : Array with arguments.

  Example       :
    CL_parse(arg, argv);
*/
static void CL_parse(int argc, char* argv[]) {
  int   i;
  char* outfile      = LP_get_option_default("-o", NULL, argc,argv);
  char* format       = LP_get_option_default("-f", "EPS", argc,argv);
  char* type         = LP_get_option_default("-k", "NA", argc,argv);
  char* pseudocounts = LP_get_option_default("-p", "0", argc,argv);

  LP_PARAMS_T* params = LP_create();
  LP_translate_cmdline(params, argc, argv);
  CL_init(params, type, format);
  for(i=0; i<argc-1; i++) {
    if(!strncmp("-i", argv[i], 2)) {               /* Load motifs */
      CL_load_motifs(params, argv[i], argv[i+1], atof(pseudocounts));
      params->is_reversecomp = FALSE;              /* Clear the reverse complement flag */
    } else if (!strcmp("-r", argv[i])) {
      if (strcmp(type, "NA") == 0) {
        params->is_reversecomp = TRUE;               /* Reverse complement next set of input motifs */
      } else {
        CL_error("Can not reverse complement non-nuclotide motifs. The \"-r\" flag was ignored.\n");
      }
    } else if(params->l_num > 0) {                 /* There is a motif loaded */
      LP_LINE_T* line = LP_get_lastline(params);   /* Logo line spec. params */
      if(!strcmp("-s", argv[i]))                   /* motif shift */
        line->shift = atoi(argv[i+1]);
      else if(!strcmp("-l", argv[i]))              /* motif label */
        E_error("Sorry, label option -l is not supported yet\n");
      // line->label = STR_copy(argv[i+1]);
      else if(!strcmp("-n", argv[i]))              /* sample number for motif */
        line->snum = atoi(argv[i+1]);
    }
  }
    if(params->l_num == 0)
      CL_error("No motifs loaded! Did you specify an input file?\n");
  CL_exit(params, outfile);
  LP_free(params);
}

/*
  Description   : Run the program.
  Parameter     :
    argc        : Number of command line arguments.
    argv        : Array with arguments.
 */
VERBOSE_T verbosity = INVALID_VERBOSE;
int main(int argc, char* argv[]) {
  if (argc <= 1) { /* No arguments ? */
    CL_usage();
  } else if (LP_get_option("-test", argc, argv) != NULL) {
    CL_run_test(argc, argv);
  } else {
    verbosity = QUIET_VERBOSE;   /* set Meta-MEME verbosity */
    CL_parse(argc, argv);        /* do all the hard work */
  }
  return(0);
}

#endif

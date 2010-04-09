/********************************************************************
 * FILE: transfac2meme.c
 * AUTHOR: William Stafford Noble, Charles E. Grant, Timothy Bailey
 * CREATE DATE: 02/24/2010
 * PROJECT: MEME suite
 * COPYRIGHT: 2010
 *
 * This file provides routines for converting motif files in
 * Transfac format to minimal MEME format.
 ********************************************************************/

#include <stdio.h>
#include "../config.h"
#include "matrix.h"
#include "array.h"
#include "alphabet.h"
#include "io.h"
#include "meme-io.h"
#include "motif.h"
#include "string-list.h"
#include "simple-getopt.h"
#include "utils.h"

int verbosity = NORMAL_VERBOSE;

typedef struct transfac2meme_options {
  BOOLEAN_T use_numbers;
  BOOLEAN_T use_accession;
  char *ids_filename;
  char *bg_filename;
  char *matrix_filename;
  char *species;
  double pseudocount;
  STRING_LIST_T *skip_ids;
} TRANS2MEME_OPTIONS_T;

/*******************************************************************************
 * WARNING THIS FUNCTION MODIFIES THE CONTENTS OF THE PASSED IN STRING
 *
 * This function splits a string at the first occurence of a delmiter
 * by replacing the delimiter with a null character.
 * After the call has returned, the passed in pointer points to the left-hand 
 * portion of the split and the return pointer points to the right hand portion.
 *
 * RETURNS a pointer to the portion of the string following the first 
 * occurence of the delimiter, or NULL if no occurences of the delimter
 * are found in the string.
 ******************************************************************************/
char *split(char *string, int delimiter) {

  char *split_point = index(string, delimiter);

  if (split_point == NULL) {
    // Couldn't split string 
    return NULL;
  }
  // Split string at delimiter by replacing with null character
  *split_point = 0;

  // Right-hand of split doesn't include the delimiter position
  return ++split_point;
}

/*******************************************************************************
 * WARNING THIS FUNCTION MODIFIES THE CONTENTS OF THE PASSED IN STRING
 * Trims initial and trailing white space from a string
 ******************************************************************************/
void trim(char *s) {
  size_t len = strlen(s);
  char *copy;
  copy_string(&copy, s);
  char *start = copy;
  char *end = copy + len - 1;
  while(isspace(*end)) { 
    *end = '\0';
    --end;
  }
  while(isspace(*start)) { 
    ++start;
  }
  if (start != copy || end != (copy + len - 1)) {
    strcpy(s, start);
  }
  myfree(copy);
}

/***********************************************************************
  Read motif from Transfac format file.
  The start of a motif is marked by an AC or ID tag.
  The end of a motif is marked by an XX tag.
 ***********************************************************************/
 MOTIF_T *read_motif_from_transfac_file(
    FILE *transfac_file, 
    ARRAY_T *background,
    int pseudocounts,
    BOOLEAN_T use_acc,
    STRING_LIST_T *species_list
  ) {

    // Read the input file.
    int num_bases = 0;
    int num_motifs = 0;
    int num_skipped = 0;
    const char *id_type = use_acc == TRUE ? "AC" : "ID";
    char *line = NULL;

    while ((line = getline2(transfac_file)) != NULL) {

      // Split the line into an initial tag and everything else.
      char *matrix_name = split(line, ' ');
      if (matrix_name != NULL) { 
        trim(matrix_name); 
      }
      char *tag = line;

      // Have we reached a new matrix?
      if (strcmp(tag, id_type) == 0) {

        // Replace all '$' in name with '_'
        size_t index = 0;
        size_t len = strlen(matrix_name);
        for (index = 0; index < len; ++index) {
          if (matrix_name[index] == '$') {
            matrix_name[index] = '_';
          }
        }

        // Read to the beginning of the motif.
        char *this_species = NULL;
        char *this_name = NULL;
        char *this_descr = NULL;

        // Old versions of TRANSFAC use pee-zero; new use pee-oh.
        char *data = NULL;
        while (strcmp(tag, "PO") != 0 && strcmp(tag, "P0") != 0) {

          line = getline2(transfac_file);
          if (line == NULL) {
            die ("Can't find PO line for TRANSFAC matrix %s.\n", matrix_name);
          }
          data = split(line, ' ');
          if (data != NULL) { 
            trim(data); 
          }
          tag = line;

          // Store the species line.
          if (strcmp(tag, "BF") == 0) { 
            add_string(data, species_list);
          }
          // Store the name line.
          else if (strcmp(tag, "NA") == 0) { 
            this_name = strdup(data); 
          }
          // Store the description line.
          else if (strcmp(tag, "DE") == 0) { 
            this_descr = strdup(data);
          }
        }

        // Count the characters in the Alphabet
        while (*data) {
          if (!isspace(*data)) {
            ++num_bases;
          }
          ++data;
        }

        if (num_bases != get_alph_size(ALPH_SIZE)) {
          die(
            "Alphabet in matrix %s doesn't match expected DNA alphabet.\n",
            matrix_name
          );
        }

        // Read the motif.
        MATRIX_T *motif_counts = NULL;
        BOOLEAN_T matrix_allocated = FALSE;
        int motif_position = 0;

        while (TRUE) {

          line = getline2(transfac_file);
          if (line == NULL) {
            break;
          }

          char *data = split(line, ' ');
          if (data != NULL) { 
            trim(data); 
          }
          tag = line;

          // Look for the end of the motif.
          if ((strcmp(tag, "XX\n") == 0) || (strcmp(tag, "//\n") == 0)) {
           break;
          }

          motif_position = atoi(tag);

          // Store the contents of this row.
          int count[4];
          char consensus;
          sscanf(
            data, 
            "%d %d %d %d %c", 
            &(count[0]), 
            &(count[1]), 
            &(count[2]), 
            &(count[3]),
            &consensus /* We don't use the consensus */
          );
          if (matrix_allocated == FALSE) {
            // Originall allocation of matrix
            matrix_allocated = TRUE;
            motif_counts = allocate_matrix(1, num_bases);
          }
          else {
            // Add new row to matrix
            ARRAY_T *count_row = allocate_array(num_bases);
            grow_matrix(count_row, motif_counts);
          }
          int i_base;
          for (i_base = 0; i_base < num_bases; i_base++) {
            set_matrix_cell(motif_position - 1, i_base, count[i_base], motif_counts);
          }
          
        }

        MOTIF_T *motif = 
          build_motif_from_counts(motif_counts, background, matrix_name, pseudocounts);
        return motif;

      }
   }

   // No motifs found
   return NULL;
}

/***********************************************************************
  Process command line options
 ***********************************************************************/
static void process_command_line(
  int argc,
  char* argv[],
  TRANS2MEME_OPTIONS_T *options
) {

  // Set default values for command line arguments
  options->use_numbers = FALSE;
  options->use_accession = FALSE;
  options->ids_filename = NULL;
  options->bg_filename = NULL;
  options->matrix_filename = NULL;
  options->pseudocount = 0.1;
  options->species = NULL;
  options->skip_ids = new_string_list();

  // Define command line options.
  int option_count = 8;
  int option_index = 0;
  cmdoption const cmdoptions[] = {
		{"bg", REQUIRED_VALUE},
		{"ids", REQUIRED_VALUE},
		{"numbers", NO_VALUE},
		{"pseudo", REQUIRED_VALUE},
		{"species", REQUIRED_VALUE},
		{"skip", REQUIRED_VALUE},
		{"use_acc", NO_VALUE},
		{"version", NO_VALUE}
  };
  simple_setopt(argc, argv, option_count, cmdoptions);

  // Define the usage message.
  char *usage = 
    "USAGE: transfac2meme [options] <matrix file>\n\n"
    "Options:\n" 
    "  -numbers print numbers instead of names as motif IDs\n"
    "  -use_acc use and print accession names instead of ID\n"
    "  -species <name> extract only motifs for this species\n"
    "  -skip <ID> IDs to skip. May be repeated to skip mutiple ids\n"
    "  -ids <idfile> file with TRANSFAC IDs, one per line\n"
    "  -bg <bfile> file with background frequencies in MEME\n"
    "              bfile format; default: uniform frequencies\n"
    "  -pseudo <A> add <A> times background frequency to\n"
    "              each count when computing letter frequencies\n"
    "              default: $pseudo_total\n"
    "\n"
    "Extract motifs from a transfac 'matrix.dat' file and print them in\n"
    "MEME Version 3.0 format.\n"
    "\n"
    "Counts are converted to frequencies using pseudo-counts determined by\n"
    "the background frequencies and the total pseudocounts (see -bg and\n"
    "-pseudo, above).  The log-odds matrix uses the background frequencies\n"
    "in the denominator and is log base 2.\n"
    "\n"
    "N.B. Dollar signs in TRANSFAC IDs are converted to underscores.\n"
    "\n"
    "Writes to standard output.\n";


  // Parse the command line.
  while (1) { 
    int c = 0;
    char* option_name = NULL;
    char* option_value = NULL;
    const char* message = NULL;

    // Read the next option, and break if we're done.
    c = simple_getopt(&option_name, &option_value, &option_index);
    if (c == 0) {
      break;
    } else if (c < 0) {
      simple_getopterror(&message);
      die("Error in command line arguments.\n%s", usage);
    }

    // Assign the parsed value to the appropriate variable
    if (strcmp(option_name, "bg") == 0){
      options->bg_filename = option_value;
    } else if (strcmp(option_name, "ids") == 0) {
      options->ids_filename = option_value;
    } else if (strcmp(option_name, "numbers") == 0) {
      options->use_numbers = TRUE;
    } else if (strcmp(option_name, "pseudo") == 0) {
      options->pseudocount = atof(option_value);
    } else if (strcmp(option_name, "skip") == 0) {
      add_string(option_value, options->skip_ids);
    } else if (strcmp(option_name, "species") == 0) {
      options->species = option_value;
    } else if (strcmp(option_name, "use_acc") == 0) {
      options->use_accession = TRUE;
    } else if (strcmp(option_name, "version") == 0) {
      fprintf(stderr, "MEME suite version %s\n", VERSION);
      exit(0);
    } 
  }

  // Read and verify the required argument.
  if (option_index + 1 != argc) {
    fprintf(stderr, usage);
    die("Mismatch in required arguments.\n");
  }
  options->matrix_filename = argv[option_index];
     
}

int main(int argc, char* argv[]) {

  TRANS2MEME_OPTIONS_T options;

  process_command_line(argc, argv, &options);

  int pseudocounts = 0; // default total pseudocounts
  char *id_type = options.use_accession == TRUE ? "AC" : "ID";

  // Create an empty list for species
  STRING_LIST_T *species_list = new_string_list();

  // Store the target IDs.
  STRING_LIST_T *id_list = NULL;
  if (options.ids_filename != NULL) {
    id_list = read_string_list_from_file(options.ids_filename);
  }

  // We're only working with DNA
  set_alphabet(verbosity, "ACGT");

  // Get the background from the given file or the NR database
  ARRAY_T *background = NULL;
  background = get_background(options.bg_filename);

  // FIXME CEG Shell script defaulted to uniform background
  // Check if we should continue to do that or if we should
  // use background from NR database.
  int i;
  int alphsize = get_alph_size(ALPH_SIZE);
  for (i = 0; i < alphsize; ++i) {
    set_array_item(i, 0.25, background);
  }

  // Open the matrix file for reading.
  FILE *matrix_file = NULL;
  if (open_file(
        options.matrix_filename, 
        "r", 
        TRUE, // Allow '-' for stdin
        "transfac file", 
        "",
        &matrix_file
      ) == FALSE) {
    die("Unable to open file %s.\n", matrix_file);
  }

  MOTIF_T *motif = NULL;
  int num_motifs = 0;
  int num_skipped = 0;
  while ((motif =
        read_motif_from_transfac_file(
          matrix_file, 
          background,
          pseudocounts,
          TRUE /* use acc.*/, 
          species_list
        )) != NULL) {

    ++num_motifs;

    // Decide whether to print the motif.

    // If no criteria are given, then print it.
    BOOLEAN_T print_it = TRUE;

    // If given a list of species, is this the right species?
    if (options.species != NULL) {
      print_it = have_substring(options.species, species_list);
      if (get_num_strings(species_list) == 0) {
        fprintf(stderr, "Warning: No species given for %s.\n", motif->id);
      }
    }
    // If we were given a list of motifs to convert,
    // was this matrix in the list?
    if (id_list != NULL) {
      print_it = have_string(motif->id, id_list);
    }
    // Were we explicitly asked to skip this one?
    if (have_string(motif->id, options.skip_ids)) {
      print_it = FALSE;
    } 

   if (print_it == TRUE) {
     print_motif_minimal_meme_format(stdout, motif, background);
    }

   free_motif(motif);

  }

  fprintf(stderr, "Converted %d motifs.\n", num_motifs);
  fprintf(stderr, "Skipped %d motifs.\n", num_skipped);
  fclose(matrix_file);

  return 0;
}

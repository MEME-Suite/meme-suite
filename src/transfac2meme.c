#include <stdio.h>
#include "../config.h"
#include "alphabet.h"
#include "io.h"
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
 * of the split and the return pointer points to the right hand portion.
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
    exit(1);
  }
  options->matrix_filename = argv[option_index];
     
}

int main(int argc, char* argv[]) {

  TRANS2MEME_OPTIONS_T options;

  process_command_line(argc, argv, &options);

  int num_bases = 4;
  double bg[] = { 0.25, 0.25, 0.25, 0.25 }; // TODO duplicate of background?
  int pseudo_total = 0; // default total pseudocounts
  char *id_type = options.use_accession == TRUE ? "AC" : "ID";

  // Create an empty list for species
  STRING_LIST_T *species_list = new_string_list();

  // Store the target IDs.
  STRING_LIST_T *id_list = NULL;
  if (options.ids_filename != NULL) {
    id_list = read_string_list_from_file(options.ids_filename);
  }

  // Read the background file
  // TODO check default behavior
  ARRAY_T *background = NULL;
  if (options.bg_filename != NULL) {
    ALPH_T alph = INVALID_ALPH;
    background = get_file_frequencies(&alph, options.bg_filename, NULL);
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
    exit(1);
  }

  // Print the MEME header.
  printf("MEME version 3.0\n\n");
  printf("ALPHABET= ACGT\n\n");
  printf("strands: + -\n\n");
  printf("Background letter frequencies (from dataset with add-one prior applied):\n");
  printf("A %f C %f G %f T %f\n\n",  bg[0], bg[1], bg[2], bg[3]);

  // Read the input file.
  int num_motifs = 0;
  int num_skipped = 0;
  char *line = NULL;
  while ((line = getline2(matrix_file)) != NULL) {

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
      while (strcmp(tag, "PO") != 0 && strcmp(tag, "P0") != 0) {

        line = getline2(matrix_file);
        if (line == NULL) {
          die ("Can't find PO line for TRANSFAC matrix %s.\n", matrix_name);
        }
        char *data = split(line, ' ');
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

      // Read the motif.
      int motif_position = 0;
      int num_seqs = 0;
      MATRIX_T *motif_counts = allocate_matrix(40,4);
      while (TRUE) {

        line = getline2(matrix_file);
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
          &consensus
        );
        int i_base;
        for (i_base = 0; i_base < num_bases; i_base++) {
          set_matrix_cell(motif_position - 1, i_base, count[i_base], motif_counts);
        }
        
      }

      int motif_width = motif_position;

      // Convert the motif to frequencies.
      for (motif_position = 0; motif_position < motif_width; ++motif_position) {
        // motif columns may have different counts
        num_seqs = 0;
        int i_base = 0;
        for (i_base = 0; i_base < num_bases; i_base++) {
          num_seqs += get_matrix_cell(motif_position, i_base, motif_counts);
        }
        for (i_base = 0; i_base < num_bases; i_base++) {
            double freq = 
              get_matrix_cell(motif_position, i_base, motif_counts) 
              + (pseudo_total * bg[i_base]) / (num_seqs + pseudo_total);
            set_matrix_cell(motif_position, i_base, freq, motif_counts); 
        }
      }

      // Decide whether to print the motif.

      // If no criteria are given, then print it.
      BOOLEAN_T print_it = TRUE;

      // If we were given a list,
      if (id_list != NULL) {
        // was this matrix in the list?
        print_it = have_string(matrix_name, id_list);
      }
      else if (options.species != NULL) {
        // is this the right species?
        print_it = have_substring(options.species, species_list);
        if (get_num_strings(species_list) == 0) {
          fprintf(stderr, "Warning: No species given for %s.\n", matrix_name);
        }
      }

      // Were we explicitly asked to skip this one?
      if (have_string(matrix_name, options.skip_ids)) {
        print_it = FALSE;
      } 
      
      // Print the motif.
      if (print_it == TRUE) {
        num_motifs++;
        fprintf(stderr, "Printing motif %s %s.\n", matrix_name, this_name);
        if (options.use_numbers == TRUE) {
          printf("MOTIF %d %s\n\n", num_motifs, matrix_name);
          printf("BL   MOTIF %d width=%d seqs=%d\n", num_motifs, motif_width, num_seqs);
        } else {
          printf("MOTIF %s %s\n", matrix_name, this_name);
          printf("BL   MOTIF %s width=%d seqs=%d\n", matrix_name, motif_width, num_seqs);
        }
        
        // PSSM for MAST
        printf("log-odds matrix: alength= %d w= %d n= 0 bayes= 0 E= 0\n", num_bases, motif_width);
        for (motif_position = 0; motif_position < motif_width; motif_position++) {
          int i_base = 0;
          double p;
          double f;
          double lo;
          for (i_base = 0; i_base < num_bases; i_base++) {
            p = get_matrix_cell(motif_position, i_base, motif_counts) / num_seqs;
            f = bg[i_base];
            lo = p > 0 ?  log(p/f)/log(2.0) : -100;
            printf("%7.3f ", lo );
          }
          printf("\n");
        }

        // PSFM for Meta-MEME
        printf("letter-probability matrix: ");
        printf("alength= %d w= %d nsites= %d E= 0\n", num_bases, motif_width, num_seqs);
        for (motif_position = 0; motif_position < motif_width; motif_position++) {
          int i_base = 0;
          for (i_base = 0; i_base < num_bases; i_base++) {
            printf(
              "%7.3f ", 
              get_matrix_cell(motif_position, i_base, motif_counts) / num_seqs
            );
          }
          printf("\n");
        }
        printf("\n");
      } else {
        num_skipped++;
        fprintf(stderr, "Skipping motif %s.\n", matrix_name);
      }
    }
  }

  fprintf(stderr, "Converted %d motifs.\n", num_motifs);
  fprintf(stderr, "Skipped %d motifs.\n", num_skipped);
  fclose(matrix_file);


  return 0;
}

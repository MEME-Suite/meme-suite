#include <libgen.h>
#include <stdlib.h>
#include <stdio.h>
#include <sys/wait.h>
#include "../config.h"
#include "build-hmm.h"
#include "dir.h"
//#include "fitevd.h"
#include "io.h"
//#include "log-hmm.h"
//#include "matrix.h"
#include "meme-io.h"
#include "metameme.h"
#include "mhmm.h"
//#include "mhmms.h"
#include "mhmm-state.h"
//#include "motif.h"
//#include "order.h"
#include "simple-getopt.h"
//#include "string-list.c"
//#include "utils.h"
#include "write-mhmm.h"

typedef enum { MEME_FORMAT, TRANSFAC_FORMAT } MOTIF_FORMAT_T;

VERBOSE_T verbosity = NORMAL_VERBOSE;

typedef struct mcast_options {
  BOOLEAN_T allow_clobber;
  BOOLEAN_T use_synth;
  BOOLEAN_T text_only;
  MOTIF_FORMAT_T motif_format;
  char *bg_filename;
  char *motif_filename;
  char *output_dirname;
  char *seq_filename;
  char *max_gap;
  char *pseudocount;
  char *eg_cost;
  char *e_thresh;
  char *p_thresh;
} MCAST_OPTIONS_T;

/***********************************************************************
  Process command line options
 ***********************************************************************/
static void process_command_line(
  int argc,
  char* argv[],
  MCAST_OPTIONS_T *options
) {

  // Set default values for command line arguments
  options->allow_clobber = FALSE;
  options->text_only = FALSE;
  options->motif_format = MEME_FORMAT;
  options->bg_filename = NULL;
  options->motif_filename = NULL;
  options->output_dirname = "mcast_out";
  options->seq_filename = NULL;
  options->max_gap = "200";
  options->pseudocount = "0.1";
  options->e_thresh = "100.0";
  options->p_thresh = "0.0005";
  options->use_synth = FALSE;

  // Define command line options.
  int option_count = 12;
  int option_index = 0;
  cmdoption const cmdoptions[] = {
		{"bg-file", REQUIRED_VALUE},
		{"pseudocounts", REQUIRED_VALUE},
		{"e-thresh", REQUIRED_VALUE},
		{"max-gap", REQUIRED_VALUE},
		{"o", REQUIRED_VALUE},
		{"oc", REQUIRED_VALUE},
		{"p-thresh", REQUIRED_VALUE},
		{"synth", NO_VALUE},
		{"text", NO_VALUE},
		{"transfac", NO_VALUE},
		{"verbosity", REQUIRED_VALUE},
		{"version", NO_VALUE},
  };
  simple_setopt(argc, argv, option_count, cmdoptions);

  // Define the usage message.
  const char *usage = 
    "USAGE: mcast [options] <query> <database>\n"
     "\n"
     "  [--bg-file <file>]       File containing n-order Markov background model\n"
     "  [--pseudocounts <b>]        Add b * background frequency to each count in query\n" 
     "                           (default: 4.0 )\n"
     "  [--e-thresh <value>]     Print matches with E-values less than E\n"
     "                           (default = 100)\n"
     "  [--max-gap <value>]      Maximum allowed distance between adjacent hits\n"
     "                           (default = 200)\n"
     "  [--o <output dir>]       Name of output directory. Existing files will not be\n"
     "                           overwritten (default=mcast_out)\n"
     "  [--oc <output dir>]      Name of output directory. Existing files will be\n"
     "                           overwritten.\n"
     "  [--p-thresh <value>]     p-value threshold for motif hits\n"
     "                           (default = 0.0005).\n"
     "  [--synth]                Use synthetic scores for distribution\n"
     "  [--text]                 Only output plain text.\n"
     "  [--transfac]             Query is in TRANSFAC format (default: MEME format)\n"
     "  [--verbosity <value>     Verbosity of error messagess\n"
     "  [--version               Reports version number for program\n";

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
    if (strcmp(option_name, "bg-file") == 0) {
      options->bg_filename = option_value;
    } else if (strcmp(option_name, "pseudocounts") == 0) {
      options->pseudocount = option_value;
    } else if (strcmp(option_name, "e-thresh") == 0) {
      options->e_thresh = option_value;
    } else if (strcmp(option_name, "max-gap") == 0) {
      options->max_gap = option_value;
    }
    else if (strcmp(option_name, "o") == 0){
      // Set output directory with no clobber
      options->output_dirname = option_value;
      options->allow_clobber = FALSE;
    }
    else if (strcmp(option_name, "oc") == 0){
      // Set output directory with clobber
      options->output_dirname = option_value;
      options->allow_clobber = TRUE;
    } else if (strcmp(option_name, "p-thresh") == 0) {
      options->p_thresh = option_value;
    } else if (strcmp(option_name, "synth") == 0) {
      options->use_synth = TRUE;
    } else if (strcmp(option_name, "text") == 0) {
      options->text_only = TRUE;
    } else if (strcmp(option_name, "transfac") == 0) {
      options->motif_format = TRANSFAC_FORMAT;
    } else if (strcmp(option_name, "verbosity") == 0) {
      verbosity = (VERBOSE_T) atoi(option_value);
    } else if (strcmp(option_name, "version") == 0) {
      fprintf(stderr, "MEME suite version %s\n", VERSION);
      exit(0);
    } 
  }

  // Read and verify the two required arguments.
  if (option_index + 2 != argc) {
    fprintf(stderr, usage);
    exit(1);
  }
  options->motif_filename = argv[option_index];
  options->seq_filename = argv[option_index+1];
     
  if (options->motif_filename == NULL) {
    die("No motif file given.\n%s", usage);
  }
  if (options->seq_filename == NULL) {
    printf("No sequence file given.\n%s", usage);
  }
}

/******************************************************************************
 * This function uses the program transfac2meme to convert a TRANSFAC format 
 * motif file into a MEME format motif file. The name of a file containing a 
 * background model is passed in the third parameter. This can be NULL.
 *****************************************************************************/
void run_transfactomeme(
  char *transfac_filename,
  char *meme_filename,
  char *bg_filename
) {

  if (verbosity >= NORMAL_VERBOSE) {
    fprintf(stderr, "%s", "Converting motif file to MEME format.\n");
  }

  // Build the command line for transfac2meme
  char cmd[128];
  int result = 0;
  if (bg_filename) {
    result = snprintf(
               cmd, 
               127, 
               "transfac2meme -bg %s %s > %s", 
               bg_filename, 
               transfac_filename,
               meme_filename
             );
  }
  else {
    result = snprintf(
               cmd, 
               127, 
               "transfac2meme %s > %s", 
               transfac_filename, 
               meme_filename
             );
  }
  if (result < 0) {
    perror("Error generating transfac2meme command string");
    die("Unable to create transfact2meme command string");
  }

  // Execute transfac2meme
  int status = system(cmd);
  // Check for interrupts
  if (WIFSIGNALED(status) && 
     (WTERMSIG(status) == SIGINT || WTERMSIG(status) == SIGQUIT)) {
       die("Interrupted while running transfac2meme");
  }
  if (status == -1) {
    // Unable to start transfac2meme
    perror("Error starting transfac2meme command");
    die("Unable to start transfact2meme command");
  }

  // Check result of running transfac2meme
  result = WEXITSTATUS(status);
  if (result != 0) {
    die("transfac2meme failed with exit status %d", result);
  }
}

/******************************************************************************
 * This function builds a star topology HMM from a MEME format motif file.
 * The HMM is stored in a text file in the output directory.
 *****************************************************************************/
void run_mhmm(
  char *motif_filename,
  char *hmm_filename
) {

  if (verbosity >= NORMAL_VERBOSE) {
    fprintf(stderr, "%s", "Creating HMM from motif file.\n");
  }

  // Build the command line for mhmm
  char cmd[128];
  int result = 0;
  result = snprintf(
             cmd, 
             127, 
             "mhmm --type star --keep-unused %s > %s", 
             motif_filename,
             hmm_filename
           );
  if (result < 0) {
    perror("Error generating mhmm command string");
    die("Unable to create mhmm command string");
  }

  // Execute mhmm
  int status = system(cmd);
  // Check for interrupts
  if (WIFSIGNALED(status) && 
     (WTERMSIG(status) == SIGINT || WTERMSIG(status) == SIGQUIT)) {
       die("Interrupted while running mhmm");
  }
  if (status == -1) {
    // Unable to start mhmm
    perror("Error starting mhmm command");
    die("Unable to start mhmm command");
  }

  // Check result of running mhmm
  result = WEXITSTATUS(status);
  if (result != 0) {
    die("mhmm failed with exit status %d", result);
  }
}

/******************************************************************************
 * This function scores a sequence database using mhmmscan
 *****************************************************************************/
void run_mhmmscan(
  MCAST_OPTIONS_T *options,
  char *hmm_filename,
  char *seq_filename,
  char *scores_filename
) {

  if (verbosity >= NORMAL_VERBOSE) {
    fprintf(stderr, "%s", "Creating HMM from motif file.\n");
  }

  // Build the command line for mhmm
  char cmd[500];
  int result = 0;
  result = snprintf(
             cmd, 
             500, 
             "%s/mhmmscan %s --fancy --allow-weak-motifs %s --p-thresh %s "
             "--max-gap %s --e-thresh %s --eg-cost 1 --pseudo-weight %s "
             "%s %s > %s", 
             BIN_DIR,
             options->text_only ? "--text" : "",
             options->use_synth ? "--use-synth" : "",
             options->p_thresh,
             options->max_gap,
             options->e_thresh,
             options->pseudocount,
             hmm_filename,
             seq_filename,
             scores_filename
           );
  if (result < 0) {
    perror("Error generating mhmmscan command string");
    die("Unable to create mhmmscan command string");
  }

  // Execute mhmm
  if (verbosity > NORMAL_VERBOSE) {
    fprintf(stderr, "Executing %s\n", cmd);
  }
  int status = system(cmd);
  // Check for interrupts
  if (WIFSIGNALED(status) && 
     (WTERMSIG(status) == SIGINT || WTERMSIG(status) == SIGQUIT)) {
       die("Interrupted while running mhmmscan");
  }
  if (status == -1) {
    // Unable to start mhmm
    perror("Error starting mhmmscan command");
    die("Unable to start mhmmscan command");
  }

  // Check result of running mhmm
  result = WEXITSTATUS(status);
  if (result != 0) {
    die("mhmmscan failed with exit status %d", result);
  }
}
int main(int argc, char* argv[]) {

  MCAST_OPTIONS_T options;
  process_command_line(argc, argv, &options);

  //
  // Create output directory
  //
  if (create_output_directory(
        options.output_dirname,
        options.allow_clobber,
        FALSE /* Don't print warning messages */
      ) != 0) {
    // Failed to create output directory.
    die("Couldn't create output directory %s.\n", options.output_dirname);
  }

  //
  // If needed, convert motif file to MEME format using transfac2meme.
  //
  char *motif_basename = basename(options.motif_filename); // Using GNU basename
  if (options.motif_format == TRANSFAC_FORMAT) {
    // Build the name for the new MEME format file in the output directory.
    char *meme_filename = concat_string(motif_basename, ".meme");
    char *meme_path = make_path_to_file(options.output_dirname, meme_filename);
    myfree(meme_filename);
    run_transfactomeme(
        options.motif_filename,
        meme_path,
        options.bg_filename
      );
    // Replace motif file name with new name.
    options.motif_filename = meme_path;
  }

  // 
  // Read the motif file
  //
  int num_motifs; // The number of motifs in the model.
  MOTIF_T   motifs[2 * MAX_MOTIFS]; // Storage for the motifs.
  STRING_LIST_T* motif_occurrences = NULL; // Strings describing occurrences of motifs 
  ARRAY_T*  background; // Background probs for alphabet.
  BOOLEAN_T has_reverse_strand = FALSE; // MEME file contained both strands
  BOOLEAN zero_spacer_emit_lo = TRUE;
  BOOLEAN allow_weak_motifs = TRUE;
  BOOLEAN motif_scoring = TRUE;
  BOOLEAN use_pvalues = TRUE;
  read_meme_file(
		options.motif_filename,
		"motif-file", // Take bg freq. from motif file.
		0.0, // pseudocount
    REQUIRE_PSPM,
		&num_motifs,
		motifs,
		&motif_occurrences,
		&has_reverse_strand,
		&background
	);

  // MCAST doesn't support requesting particular motifs
  // so create an empty string list.
  STRING_LIST_T* requested_motifs = new_string_list();
  ORDER_T*  order_spacing = NULL; // Start topology doesn't use order spacing.
  MATRIX_T* transp_freq = NULL; // Matrix of inter-motif transitions freqs.
  MATRIX_T* spacer_ave = NULL;  // Matrix of average spacer lengths.
  double    trans_pseudo = DEFAULT_TRANS_PSEUDO; // Transition pseudocount.
  double    spacer_pseudo = DEFAULT_SPACER_PSEUDO; // Spacer (self-loop) pseudocount.
  process_raw_motifs_for_model(
    &num_motifs,
    motifs,
    motif_occurrences,
    requested_motifs,
    has_reverse_strand,
    TRUE, // Keep unused motifs
    0.0, // P-value threshold - no filtering by motif p-value
    0.0, // E-value threshold - no filtering by motif E-value
    0.0, // Complexity threshold - no filtering by motif complexity
    &order_spacing, // Order spacing, not used by star toplogy.
    &transp_freq,
    &spacer_ave,
    trans_pseudo,
    spacer_pseudo
  );

  //
  // Build the HMM
  //
  MHMM_T*  the_hmm = NULL;
  build_star_hmm(
    background,
    DEFAULT_SPACER_STATES, // number of spacer states
    motifs,
    num_motifs,
    FALSE, // Don't represent spacers as free insertion modules
    &the_hmm
  );
  
  // Add some global information.
  copy_string(&(the_hmm->motif_file), options.motif_filename);

  //
  // WRITING THE HMM
  //
  char *hmm_basename = concat_string(motif_basename, ".mhmm");
  char *hmm_path = make_path_to_file(options.output_dirname, hmm_basename);
  myfree(hmm_basename);
  FILE *hmm_file = fopen(hmm_path, "w");
  // Print the header.
  write_header(
    "mcast", 
    "",
    "",
    options.motif_filename,
    NULL,
    NULL, 
    hmm_file
  );
  // Print the body.
  write_mhmm(verbosity, the_hmm, hmm_file);
  // Print the program parameters.
  fprintf(hmm_file, "Program parameters for mhmm\n");
  fprintf(hmm_file, "  MEME file: %s\n", options.motif_filename);
  fprintf(hmm_file, "  Motifs:");
  write_string_list(" ", requested_motifs, hmm_file);
  fprintf(hmm_file, "\n");
  fprintf(
    hmm_file,
    "  Model topology: %s\n",
    convert_enum_type(STAR_HMM, HMM_STRS, NUM_HMM_T)
  );
  fprintf(hmm_file, "  States per spacer: %d\n", DEFAULT_SPACER_STATES);
  fprintf(
    hmm_file,
    "  Spacers are free-insertion modules: %s\n",
     boolean_to_string(FALSE)
  );
  fprintf(hmm_file, "\n");
  fclose(hmm_file);

  //
  // Read and score the sequences using mhmmscan.
  //
  char *score_path = NULL;
  if (options.text_only == TRUE) {
    score_path = make_path_to_file(options.output_dirname, "mcast.txt");
  }
  else {
    score_path = make_path_to_file(options.output_dirname, "mcast.html");
  }
  run_mhmmscan(&options, hmm_path, options.seq_filename, score_path);

  //
  // Clean up
  //
  if (options.motif_format == TRANSFAC_FORMAT) {
    // If transfac format was used we have to 
    // clean up the string naming the MEME format
    // motif file.
    myfree(options.motif_filename);
  }
  myfree(hmm_path);
  myfree(score_path);

  return 0;

}



/********************************************************************
 * FILE: motiph.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 12/17/2004
 * PROJECT: EVOMCAST
 * COPYRIGHT: 2004, UW
 ********************************************************************/

#include <assert.h>
#include <stdio.h>
#include <string.h>
#include "alignment.h"
#include "alphabet.h"
#include "clustalw-io.h"
#include "evomodel.h"
#include "fasta-io.h"
#include "meme-io.h"
#include "mhmm-state.h"
#include "motif.h"
#include "motiph-scoring.h"
#include "pssm.h"
#include "seq.h"
#include "simple-getopt.h"
#include "tree.h"
#include "object-list.h"
#include "metameme-macros.h"

char* program_name = NULL;
VERBOSE_T verbosity = NORMAL_VERBOSE;

// Nucleotide alphabet order as in motif.h
extern char alphabet[];

static TREE_T* trim_tree_to_alignment(TREE_T* tree, ALIGNMENT_T* alignment);
static ARRAY_T* read_bg_from_file(char* bg_filename);
static ARRAY_T* read_bg_from_alignment(
  ALIGNMENT_T* alignment, 
  MODEL_TYPE_T model_type
);

/*************************************************************************
 * Entry point for motiph
 *************************************************************************/
int main(int argc, char *argv[]) {

  BOOLEAN_T use_selected_motif_index = FALSE;
  BOOLEAN_T use_file_list = FALSE;
  char* bg_filename = NULL;
  char* motif_name = "motif"; // Use this motif name in the output.
  char* seq_name = NULL;      // Use this sequence name in the output.
  int selected_motif_index = 0;
  double pthresh = 1e-6;
  double gap_cost = 0.0;
  double fg_rate = 1.0;
  double bg_rate = 1.0;
  double purine_pyrimidine = 1.0; // r
  double transition_transversion = 0.5; // R
  double pseudocount = 0.1;
  GAP_SUPPORT_T gap_support = SKIP_GAPS;
  MODEL_TYPE_T model_type = F81_MODEL;
  BOOLEAN_T use_halpern_bruno = FALSE;

  program_name = "motiph";

  /**********************************************
   * COMMAND LINE PROCESSING
   **********************************************/

  // Define command line options. (FIXME: Repeated code)
  cmdoption const motiph_options[] = {
    {"list", NO_VALUE},
    {"hb", NO_VALUE},
    {"pthresh", REQUIRED_VALUE},
    {"model", REQUIRED_VALUE},
    {"pur-pyr", REQUIRED_VALUE},
    {"transition-transversion", REQUIRED_VALUE},
    {"bg", REQUIRED_VALUE},
    {"fg", REQUIRED_VALUE},
    {"gap", REQUIRED_VALUE},
    {"gap-cost", REQUIRED_VALUE},
    {"motif", REQUIRED_VALUE},
    {"motif-name", REQUIRED_VALUE},
    {"bgfile", REQUIRED_VALUE},
    {"sequence-name", REQUIRED_VALUE},
    {"pseudocount", REQUIRED_VALUE},
    {"verbosity", REQUIRED_VALUE}
  };

  int option_index = 0;

  // Define the usage message.
  char      usage[1000] = "";
  strcat(usage, "USAGE: motiph [options] <alignment> <tree> <motif>\n");
  strcat(usage, "\n");
  strcat(usage, "   Options:\n");

  // Evolutionary model parameters.
  strcat(usage, "     --hb\n");
  strcat(usage, "     --list\n");
  strcat(usage, "     --model single|average|jc|k2|f81|f84|hky|tn");
  strcat(usage, " (default=f81)\n");
  strcat(usage, "     --pur-pyr <float> (default=1.0)\n");
  strcat(usage, "     --transition-transversion <float> (default=0.5)\n");
  strcat(usage, "     --bg <float> (default=1.0)\n");
  strcat(usage, "     --fg <float> (default=1.0)\n");
  strcat(usage, "     --gap skip | fixed | wildcard | minimum");
  strcat(usage, " (default=skip)\n");
  strcat(usage, "     --gap-cost <float> (default=0.0)\n");

  // Motif parameters.
  strcat(usage, "     --motif <int> (default=all)\n");
  strcat(usage, "     --motif-name <string> (default from motif file)\n");

  // Miscellaneous parameters
  strcat(usage, "     --sequence-name <string> (default first sequence" \
                " in alignment)\n");
  strcat(usage, "     --pthresh <float> (default 1e-6)\n");
  strcat(usage, "     --bgfile <background> (default from motif file)\n");
  strcat(usage, "     --pseudocount <float> (default=0.1)\n");
  strcat(usage, "     --verbosity [1|2|3|4] (default 2)\n");
  strcat(usage, "\n");


  // Parse the command line.
  if (simple_setopt(argc, argv, 16, motiph_options) != NO_ERROR) {
    die("Error processing command line options: option name too long.\n");
  }

  while (TRUE) { 
    int c = 0;
    char* option_name = NULL;
    char* option_value = NULL;
    const char * message = NULL;

    // Read the next option, and break if we're done.
    c = simple_getopt(&option_name, &option_value, &option_index);
    if (c == 0) {
      break;
    } else if (c < 0) {
      (void) simple_getopterror(&message);
      die("Error processing command line options (%s)\n", message);
    }
    
    if (strcmp(option_name, "model") == 0) {
      if (strcmp(option_value, "jc") == 0) {
        model_type = JC_MODEL;
      } else if (strcmp(option_value, "k2") == 0) {
        model_type = K2_MODEL;
      } else if (strcmp(option_value, "f81") == 0) {
        model_type = F81_MODEL;
      } else if (strcmp(option_value, "f84") == 0) {
        model_type = F84_MODEL;
      } else if (strcmp(option_value, "hky") == 0) {
        model_type = HKY_MODEL;
      } else if (strcmp(option_value, "tn") == 0) {
        model_type = TAMURA_NEI_MODEL;
      } else if (strcmp(option_value, "single") == 0) {
        model_type = SINGLE_MODEL;
      } else if (strcmp(option_value, "average") == 0) {
        model_type = AVERAGE_MODEL;
      } else {
        die("Unknown model: %s\n", option_value);
      }
    } else if (strcmp(option_name, "hb") == 0){
        use_halpern_bruno = TRUE;
    } else if (strcmp(option_name, "pur-pyr") == 0){
        purine_pyrimidine = atof(option_value);
    } else if (strcmp(option_name, "transition-transversion") == 0){
        transition_transversion = atof(option_value);
    } else if (strcmp(option_name, "bg") == 0){
      bg_rate = atof(option_value);
    } else if (strcmp(option_name, "fg") == 0){
      fg_rate = atof(option_value);
    } else if (strcmp(option_name, "pthresh") == 0){
      pthresh = atof(option_value);
    } else if (strcmp(option_name, "gap") == 0){
      if (strcmp(option_value, "skip") == 0) {
        gap_support = SKIP_GAPS;
      } else if (strcmp(option_value, "fixed") == 0) {
        gap_support = FIXED_GAP_COST;
      } else if (strcmp(option_value, "wildcard") == 0) {
        gap_support = WILDCARD_GAP;
      } else if (strcmp(option_value, "minimum") == 0) {
        gap_support = MIN_GAPS;
      } else {
        die("Unknown gap handling method: %s\n", option_value);
      }
    } else if (strcmp(option_name, "gap-cost") == 0) {
      gap_cost = atof(option_value);
    } else if (strcmp(option_name, "motif") == 0){
        use_selected_motif_index = TRUE;
        selected_motif_index = atoi(option_value) - 1;
    } else if (strcmp(option_name, "motif-name") == 0){
        motif_name = option_value;
    } else if (strcmp(option_name, "list") == 0){
      use_file_list = TRUE;
    } else if (strcmp(option_name, "bgfile") == 0){
      bg_filename = option_value;
    } else if (strcmp(option_name, "sequence-name") == 0){
        seq_name = option_value;
    } else if (strcmp(option_name, "pseudocount") == 0){
        pseudocount = atof(option_value);
    } else if (strcmp(option_name, "verbosity") == 0){
        verbosity = atoi(option_value);
    }
  }

  // Must have tree and alignment file names
  if (argc != option_index + 3) {
    fprintf(stderr, usage);
    exit(EXIT_FAILURE);
  } 

  /****************************************************
   * Read the names of the alignments or sequence files
   ****************************************************/
  STRING_LIST_T* filenames = NULL;
  int num_filenames = 0;
  if (use_file_list) {
    filenames = read_string_list_from_file(argv[option_index]);
    num_filenames = get_num_strings(filenames);
  }
  else {
    filenames = new_string_list();
    add_string(argv[option_index], filenames);
    num_filenames = 1;
  }
  option_index++;

  /**********************************************
   * Read the phylogenetic tree.
   **********************************************/
  char* tree_filename = NULL;
  TREE_T* tree = NULL;
  TREE_T* trimmed_tree = NULL;
  tree_filename = argv[option_index];
  option_index++;
  tree = read_tree_from_file(tree_filename);

  /**********************************************
   * Read the motifs.
   **********************************************/
  char* meme_filename = argv[option_index];
  int num_motifs = 0; 
  MOTIF_T motifs[2 * MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand = FALSE;
  ARRAY_T* bg_freqs = NULL;
  option_index++;
  read_meme_file(
    meme_filename, 
    &num_motifs, 
    motifs, 
    &motif_occurrences,
    &has_reverse_strand, 
    &bg_freqs
  );
  // If both strands, make reverse complements.
  if (has_reverse_strand) {
    add_reverse_complements(&num_motifs, motifs);
  }

  /**********************************************
   * Determine the background frequencies.
   **********************************************/
  if (bg_filename != NULL) {
    // Discard bg freqs taken from motif file in favor
    // of freqs taken from specified bg file.
    free_array(bg_freqs);
    bg_freqs = read_bg_from_file(bg_filename);
    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(stderr, "Read background frequencies from %s.\n", bg_filename);
    }
  } 
  else {
    // We've already taken the background freq. from motif file 
    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(stderr, "Read background frequencies from MEME file.\n");
    } 
  }

//FIXME: tlb
// I will move this stuff to its own function and add a switch
// to select using the empirical column frequencies rather than
// the ones predicted using the model.  This should probably
// move to alignment.c.
    // Consider each alignment in turn.
  int file_index;
  ALIGNMENT_T* alignment = NULL;
  ARRAY_T* alignment_column_freqs = NULL;
  OBJECT_LIST_T* alignment_column_freqs_list = new_object_list();
    for(file_index = 0; file_index < num_filenames; file_index++) { 
      char* filename = get_nth_string(file_index, filenames);

      if (verbosity >= NORMAL_VERBOSE && !(file_index % 100)) {
	fprintf(
	  stderr, 
	  "Compute background: alignment file number %d of %d total files.\r",
	  file_index+1, num_filenames
	);
      }

      // Read the alignment.
      alignment = read_alignment_from_clustalw_file(filename);
      STRING_LIST_T* alignment_species = get_species_names(alignment);
      sort_string_list(alignment_species); // Is this necessary?

      alignment_column_freqs = 
        (ARRAY_T*)retrieve_object(
          alignment_species, 
          alignment_column_freqs_list
        );
      
      if (alignment_column_freqs) {
        (void) build_alignment_column_counts(alignment, alignment_column_freqs);
        // objects in lists are references, so no need to re-store
	// after modification
      } 
      // Didn't find frequencies for this species list, so create it.
      else {
        alignment_column_freqs = build_alignment_column_counts(alignment, NULL);
        store_object(
          (void*)alignment_column_freqs,
          alignment_species,
          alignment_column_freqs_list
        );
      }
      free_alignment(alignment);
   }
   // Convert counts to frequencies.
   while ( 
     (alignment_column_freqs = retrieve_next_object(alignment_column_freqs_list)
     ) != NULL 
   )
   {
     int num_freqs = get_array_length(alignment_column_freqs);
     int alph_size = get_alph_size(ALPH_SIZE);
     int num_leaves = NINT(pow(num_freqs, 1.0/alph_size));
     char* alignment_col = mymalloc((num_leaves + 1) * sizeof(char));
     double total_counts = 0.0;
     int i;
     for (i=0; i<num_freqs; i++) {
       total_counts += get_array_item(i, alignment_column_freqs);
     }
     for (i=0; i<num_freqs; i++) {
       double f = get_array_item(i, alignment_column_freqs);
       set_array_item(i, f/total_counts, alignment_column_freqs);
       unhash_alignment_col(
         i, 				//col_index
         alignment_col,
         num_leaves
      );
       //printf("%s %g %g\n", alignment_col, f, f/total_counts);
     }
   }

  /**************************************************************
  * Score each of the alignments for each of the selected motifs.
  **************************************************************/
  int motif_index;
  //int file_index;
  //ALIGNMENT_T* alignment = NULL;
  for(motif_index = 0; motif_index < num_motifs; motif_index++) {

    if (use_selected_motif_index && (motif_index != selected_motif_index)) {
      continue;
    }

    MOTIF_T* motif = &(motifs[motif_index]);
    int window_size = motif->length;
    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(
        stderr, 
        "Using motif %s of width %d.\n",
        get_motif_id(motif), motif->length
      );
    }

    // Build an array of evolutionary models for each position in the motif.
    EVOMODEL_T** models = make_motif_models(
      motif, 
      bg_freqs,
      model_type,
      pseudocount, 
      fg_rate, 
      bg_rate, 
      purine_pyrimidine, 
      transition_transversion, 
      use_halpern_bruno
    );

    STRING_LIST_T* alignment_species = NULL;
    MATRIX_T* pssm = NULL;
    ARRAY_T* alignment_col_probs = NULL;
    ARRAY_T* pv_lookup = NULL;
    OBJECT_LIST_T* pssm_list = new_object_list();
    OBJECT_LIST_T* alignment_col_probs_list = new_object_list();
    OBJECT_LIST_T* pv_lookup_list = new_object_list();

    // Consider each alignment in turn.
    for(file_index = 0; file_index < num_filenames; file_index++) { 
      char* filename = get_nth_string(file_index, filenames);

      if (verbosity >= NORMAL_VERBOSE && !(file_index % 100)) {
	fprintf(
	  stderr, 
	  "Using alignment file number %d of %d total files.\n",
	  file_index+1, num_filenames
	);
      }

      // Read the alignment.
      alignment = read_alignment_from_clustalw_file(filename);

      // Get the names of the species in the alignment.
      alignment_species = get_species_names(alignment);
      sort_string_list(alignment_species); // Is this necessary?

      // Try to retrieve the pre-computed PSSM from memory.
      pssm = (MATRIX_T*)retrieve_object(alignment_species, pssm_list);

      // Did we fail to retrieve it?
      if (pssm == NULL) {
        if (verbosity > NORMAL_VERBOSE) {
          fprintf(stderr, "Building PSSM for %s.\n",
          combine_string_list(alignment_species, "-"));
        }

	// Trim the tree to match the species in the alignment.
	trimmed_tree = trim_tree_to_alignment(tree, alignment);

        // Build PSSM for motiph
        pssm = build_alignment_pssm(
          alignment_species,
          window_size + 1, 
          models, 
          trimmed_tree, 
          gap_support
        );
        free_tree(TRUE, trimmed_tree);

        // The first row of the PSSM contains the  probabilities for 
        // the alignment columns given the background model.
	// Remove that row from the PSSM and use it as the background
	// probabilities for computing p-values.
//FIXME: test for using probs in model vs. input file
        //alignment_col_probs = allocate_array(get_num_cols(pssm)); 
        //copy_array(get_matrix_row(0, pssm), alignment_col_probs);
        remove_matrix_row(0, pssm);
        alignment_col_probs = 
          retrieve_object(alignment_species, alignment_column_freqs_list);

        // Build tables to translate log-odds scores to p-values
        scale_pssm(pssm, 100);
        pv_lookup = get_pv_lookup(
          pssm, 
          100,
          get_num_cols(pssm), 
          alignment_col_probs
        );

        // Store them for later use.
        store_object(
          (void*)pssm,
          alignment_species,
          pssm_list
        );
        store_object(
          (void*)alignment_col_probs,
          alignment_species, 
          alignment_col_probs_list
        );
        store_object(
          (void*)pv_lookup,
          alignment_species,
          pv_lookup_list
        );
      }

      // We got the PSSM, so get the other stuff that goes with it.
      else {
        if (verbosity > NORMAL_VERBOSE) {
          fprintf(stderr, "Retrieved PSSM for %s.\n",
          combine_string_list(alignment_species, "-"));
        }

        alignment_col_probs 
          = (ARRAY_T*) retrieve_object(alignment_species,
              alignment_col_probs_list);
        pv_lookup
          = (ARRAY_T*) retrieve_object(alignment_species,
              pv_lookup_list);
      }

      // free list of species
      free_string_list(alignment_species);

      // Build a table for converting the index into the alignment 
      // to an index into ungapped reference sequence.
      int* coord_conv_table = make_alignment_to_seq_table(0, alignment);

      score_sequence_in_alignment(
        0, 
        alignment, 
        motif_name, 
        motif->id,
        seq_name, 
        window_size,
        models, 
        pssm,
        pv_lookup,
        coord_conv_table,
        gap_support, 
        gap_cost,
        pthresh
      );
      free_alignment(alignment);
    } // score current alignment

    if (models != NULL) {
      int model_index;
      int num_models = motif->length + 1;
      for (model_index = 0; model_index < num_models; model_index++) {
        free_model(models[model_index]);
      }
      myfree(models);
    }
    free_object_list((void*)free_matrix, pssm_list);
    free_object_list((void*)free_array, pv_lookup_list);
  } // score using current motif

  for (motif_index = 0; motif_index < num_motifs; motif_index++) {
    free_matrix(motifs[motif_index].freqs);
  }

  /**********************************************
   * Clean up.
   **********************************************/
  //free_object_list((void*)free_array, alignment_col_probs_list);
  free_array(bg_freqs);
  free_tree(TRUE, tree);
  free_string_list(filenames);

  return(0);
} // main

/*******************************************************************
  Read the background nucleotide frequenices from a file
 ********************************************************************/
ARRAY_T* read_bg_from_file(char* bg_filename) {

  FILE* bg_file = NULL;
  if (open_file(bg_filename, "r", TRUE, "background", 
                "background nucleotide frequencies", &bg_file) == 0) {
    die("Couldn't open the file %s.\n", bg_filename);
  }
  
  // Read four nucleotide frequencies from file
  const int bufsize = 80;
  char line[bufsize];
  char word[bufsize];
  int num_read = 0;
  float a_freq = 0.0;
  float c_freq = 0.0;
  float t_freq = 0.0;
  float g_freq = 0.0;
  while (TRUE) {
    if (fgets(line, 80, bg_file) == NULL) {
      break;
    }
    if (sscanf(line, "# %s", word) == 1) {
      continue;
    }
    if (sscanf(line, "A %f", &a_freq) == 1) {
      num_read++;
      continue;
    }
    if (sscanf(line, "C %f", &c_freq)) {
      num_read++;
      continue;
    }
    if (sscanf(line, "G %f", &g_freq) == 1) {
      num_read++;
      continue;
    }
    if (sscanf(line, "T %f", &t_freq) == 1) {
      num_read++;
      continue;
    }
    // Once we've read the four frequences we don't
    // need to read any more.
    if (num_read == 4) {
      break;
    }
  }

  fclose(bg_file);

  if (num_read != 4) {
    die("Can't read background frequences from file %s.\n", bg_filename);
  }

  int alph_size = get_alph_size(ALPH_SIZE);
  ARRAY_T* bg_freqs = allocate_array(alph_size);
  int index = 0;
  index = alphabet_index('A', alphabet);
  set_array_item(index, a_freq, bg_freqs);
  index = alphabet_index('C', alphabet);
  set_array_item(index, c_freq, bg_freqs);
  index = alphabet_index('G', alphabet);
  set_array_item(index, g_freq, bg_freqs);
  index = alphabet_index('T', alphabet);
  set_array_item(index, t_freq, bg_freqs);

  return bg_freqs;
}

/*******************************************************************
  Determine the background nucleotide frequencies from an alignment.
 ********************************************************************/
static ARRAY_T* read_bg_from_alignment(
  ALIGNMENT_T* alignment, 
  MODEL_TYPE_T model_type
)
{
  // Set up the frequency array.
  ARRAY_T* bg_freqs;
  if (model_type == SINGLE_MODEL) {
    SEQ_T* seq = get_alignment_sequence(0, alignment);
    bg_freqs = get_sequence_freqs(seq);
    free_seq(seq);
    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(stderr, "Computing background frequencies from %s.\n",
              get_seq_name(seq));
    }
  } else {
    bg_freqs = get_alignment_freqs(alignment);
    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(stderr, "Computing background frequencies from alignment.\n");
    }
  }
  if (verbosity >= NORMAL_VERBOSE) {
    fprintf(stderr, "Background frequencies: ");
    print_array(bg_freqs, 6, 3, TRUE, stderr);
  }

  return bg_freqs;
}

TREE_T* trim_tree_to_alignment(TREE_T* tree, ALIGNMENT_T* alignment) {

  // Trim species from the tree that aren't in the alignment.
  STRING_LIST_T* species_names = get_species_names(alignment);
  TREE_T* trimmed_tree = trim_tree(TRUE, tree, species_names);
  free_string_list(species_names);
  if (verbosity >= HIGH_VERBOSE) {
    fprintf(stderr, "Trimmed tree: ");
    write_tree(trimmed_tree, stderr);
  }

  return trimmed_tree;

}

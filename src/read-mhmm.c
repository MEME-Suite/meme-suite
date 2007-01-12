/*************************************************************************
 * FILE: read-mhmm.c
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 8-12-97
 * PROJECT: MHMM
 * COPYRIGHT: 1997-2001, Columbia University
 * DESCRIPTION: Functions for reading HMMs in MHMM format.
 *************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <string.h>
#include "utils.h"
#include "build-hmm.h"
#include "mhmm-state.h"
#include "alphabet.h"
#include "array.h"
#include "read-mhmm.h"

/*************************************************************************
 * Read a single HMM state in MHMM format.
 *************************************************************************/
#define BUF_LENGTH 100
static void read_mhmm_state
  (FILE * const   model_file,
   const int      i_state, 
   MHMM_STATE_T * this_state)
{
  int state_num;    /* State index read from file. */
  int alph_size;    /* Number of characters in the alphabet. */
  int i_alph;       /* Index of the current letter. */
  int num_scan;     /* Number of items scanned by fscanf(). */
  char buffer[BUF_LENGTH]; /* Buffer for reading strings from the file. */
  ATYPE this_emit;

  /* Read the state index and make sure it's the right one. */
  num_scan = fscanf(model_file, " State: %d", &state_num);
  assert(num_scan == 1);
  assert(state_num == i_state);
#ifdef NDEBUG
  num_scan = i_state; /* Avoid compiler warning. */
#endif

  /* Read other state characteristics. */
  num_scan = fscanf(model_file, " type: %s", &(buffer[0]));
  assert(num_scan == 1);
  this_state->type = convert_enum_type_str(buffer, INVALID_STATE, STATE_STRS,
					   NUM_STATE_T);
  num_scan = fscanf(model_file, " i_motif: %d", &(this_state->i_motif));
  assert(num_scan == 1);
  num_scan = fscanf(model_file, " motif_id: %s", this_state->motif_id);
  assert(num_scan == 1);
  num_scan = fscanf(model_file, " i_position: %d", &(this_state->i_position));
  assert(num_scan == 1);
  num_scan = fscanf(model_file, " id_char: %c", &(this_state->id_char));
  assert(num_scan == 1);
  assert(this_state->id_char != '\0');
  num_scan = fscanf(model_file, " num_sites: %lf", &(this_state->num_sites));
  assert(num_scan == 1);

  /* Allocate space for the emission distributions. */
  this_state->emit = allocate_array(get_alph_size(ALL_SIZE));
  this_state->emit_odds = allocate_array(get_alph_size(ALL_SIZE));

  /* Read emission distribution from non-start-or-end states. */
  alph_size = get_alph_size(ALPH_SIZE);
  if ((this_state->type != START_STATE) && (this_state->type != END_STATE)) {
    fscanf(model_file, " emit: ");
    for (i_alph = 0; i_alph < alph_size; i_alph++) {
      num_scan = fscanf(model_file, PROB_SCAN, &this_emit);
      set_array_item(i_alph, this_emit, this_state->emit);
      assert(num_scan == 1);
    }

    /* Normalize the probabilities. */
    normalize(0.00001, this_state->emit);

    /* Calculate probabilities for ambiguous characters. */
    fill_in_ambiguous_chars(FALSE, this_state->emit);
  }

  /* Assign 1.0 probabilities to start and end emissions. */
  else {
    for (i_alph = 0; i_alph < get_alph_size(ALL_SIZE); i_alph++) {
      set_array_item(i_alph, 1.0, this_state->emit);
    }
  }
}


/*************************************************************************
 * Read an HMM transition matrix in MHMM format.
 *************************************************************************/
static void read_mhmm_trans
  (FILE *    model_file, 
   const int num_states,
   MATRIX_T* trans) 
{
  int       num_rows;      /* Number of rows and columns (equal). */
  int       num_cols;
  int       i_row;         /* Row and column indices. */
  int       i_col;
  int       num_scan;      /* Number of items scanned by fscanf(). */
#ifndef NO_RENORMALIZE
  int       one_col;       /* Index of the column in which 1.0 appears. */
  MTYPE     row_sum;       /* Sum of given row (except for the 1.0 entry). */
  BOOLEAN_T found_one;     /* Does this column contain an entry of 1.0? */
  BOOLEAN_T found_nonzero; /* ... or an entry other than 0.0? */
#endif
  MTYPE     matrix_item;


  num_scan = fscanf(model_file, " Transition probability matrix (%d x %d):",
		    &num_rows, &num_cols);
  assert(num_scan == 2);
  assert((num_states == num_rows) && (num_states == num_cols));

  /* Read the matrix. */
  for (i_row = 0; i_row < num_states; i_row++) {
    for (i_col = 0; i_col < num_states; i_col++) {
      num_scan = fscanf(model_file, PROB_SCAN, &matrix_item);
      set_matrix_cell(i_row, i_col, matrix_item, trans);
      assert(num_scan == 1);
    }
  }

#ifndef NO_RENORMALIZE
  /* Values close to 1.0 get easily pushed to 1.0, so fix 'em. */
  for (i_row = 0; i_row < num_states; i_row++) {

    /* Find out if there's a 1.0 and something nonzero in this row. */
    found_one = FALSE;
    found_nonzero = FALSE;
    one_col = 0; /* To prevent compiler warning. */
    for (i_col = 0; i_col < num_states; i_col++) {
      if (get_matrix_cell(i_row, i_col, trans) == 1.0) {
	found_one = TRUE;
	one_col = i_col;
      } else if (get_matrix_cell(i_row, i_col, trans) != 0.0) {
	found_nonzero = TRUE;
      }
      if (found_one && found_nonzero) {
	break;
      }
    }

    /* If so, add up everything else and subtract it from the 1.0 entry. */
    if (found_one && found_nonzero) {
      fprintf(stderr, "Renormalizing row %d of the transition matrix: ",
	      i_row);
      row_sum = 0.0;
      for (i_col = 0; i_col < num_states; i_col++) {
	if (i_col != one_col) {
	  row_sum += get_matrix_cell(i_row, i_col, trans);
	}
      }
      incr_matrix_cell(i_row, one_col, -row_sum, trans);
      fprintf(stderr, "trans[%d,%d]=%g\n", i_row, one_col, 
	      get_matrix_cell(i_row, one_col, trans));
    }
  }
#endif

  num_scan = fscanf(model_file, " End of MHMM");
  assert(num_scan == 0);
}


/*************************************************************************
 * See .h file for description.
 *************************************************************************/
void read_mhmm
  (FILE*    model_file,  /* The file to be read from. */
   MHMM_T** the_hmm)     /* The HMM (not pre-allocated). */
{
  char buffer[BUF_LENGTH];    /* Buffer for reading from file. */
  char version[BUF_LENGTH];   /* Buffer for reading from file. */
  int  type;          /* Type of model (MHMM or HMMER). */
  int  num_states;    /* Number of states in the model. */
  int  num_spacers;   /* Number of spacers in the model. */
  int  spacer_states; /* Number of states per spacer. */
  int  alph_size;     /* Number of characters in the alphabet. */
  int  i_state;       /* Index of the current state. */
  int  num_scan;      /* Number of items scanned by fscanf(). */
  ARRAY_T* motif_widths;	// Array to hold motif widths 

  if (verbosity >= NORMAL_VERBOSE) {
    fprintf(stderr, "Reading HMM: ");
  }

  /* Skip the header. */
  num_scan = 0;
  while (num_scan != 1) {
    if (fgets(buffer, BUF_LENGTH, model_file) == NULL) {
      die("Can't find Meta-MEME version number.\n");
    }
    num_scan = sscanf(buffer, "MHMM v%s", version);
  }
  assert(strlen(version) < BUF_LENGTH);

  // Read the header information.
  num_scan = fscanf(model_file, " type: %s", &(buffer[0]));
  assert(num_scan == 1);
  type = convert_enum_type_str(buffer, INVALID_HMM, HMM_STRS, NUM_HMM_T);
  num_scan = fscanf(model_file, " num_states: %d", &num_states);
  assert(num_scan == 1);
  num_scan = fscanf(model_file, " num_spacers: %d", &num_spacers);
  assert(num_scan == 1);
  num_scan = fscanf(model_file, " spacer_length: %d", &spacer_states);
  assert(num_scan == 1);
  num_scan = fscanf(model_file, " alph_size: %d", &alph_size);
  assert(num_scan == 1);

  // Set up the alphabet.
  num_scan = fscanf(model_file, " alphabet: %s", buffer);
  assert(num_scan == 1);
  set_alphabet(verbosity, buffer);

  // Allocate the HMM.
  allocate_mhmm(num_states, the_hmm);

  // Store information that we have read so far.
  (*the_hmm)->type = type;
  (*the_hmm)->num_states = num_states;
  (*the_hmm)->num_spacers = num_spacers;
  (*the_hmm)->spacer_states = spacer_states;
  (*the_hmm)->alph_size = alph_size;
  strcpy((*the_hmm)->alphabet, get_alphabet(FALSE));
  (*the_hmm)->ambigs = get_alph_size(AMBIG_SIZE);

  // Read the background distribution.
  num_scan = fscanf(model_file, " background: ");
  assert(num_scan == 0);

  /* N.B. We can't read directly into the model's background because
     it contains the alphabet plus ambiguous characters.  Hence
     the following shenanigans.  */
  {
    int i;
    ARRAY_T* background;

    background = allocate_array(get_alph_size(ALPH_SIZE));
    read_array(model_file, background);
    for (i = 0; i < get_alph_size(ALPH_SIZE); i++) {
      set_array_item(i, get_array_item(i, background), (*the_hmm)->background);
    }
    free_array(background);
  }

  // Extend the distribution to account for ambiguous characters.
  fill_in_ambiguous_chars(FALSE, (*the_hmm)->background);

  // Read the optional fields.
  if (fscanf(model_file, " description: %[^\n]", buffer) == 1) {
    copy_string(&((*the_hmm)->description), buffer);
  }
  if (fscanf(model_file, " motif_file: %s", buffer) == 1) {
    copy_string(&((*the_hmm)->motif_file), buffer);
  }
  if (fscanf(model_file, " sequence_file: %s", buffer) == 1) {
    copy_string(&((*the_hmm)->sequence_file), buffer);
  }

  /* Read in each state. */
  motif_widths = allocate_array(num_states);  // tlb; need to set widths
  for (i_state = 0; i_state < num_states; i_state++) {
    if (verbosity >= NORMAL_VERBOSE)
      fprintf(stderr, "%d\r", i_state);		// tlb; replace " " with \r
    read_mhmm_state(model_file, i_state, &((*the_hmm)->states[i_state]));
    // Save motif width when you know it.
    if ((*the_hmm)->states[i_state].type == END_MOTIF_STATE) {
      set_array_item((*the_hmm)->states[i_state].i_motif,  // Motif index.
        (*the_hmm)->states[i_state].i_position + 1,	// Width of motif. 
        motif_widths);
    }
  }
  if (verbosity >= NORMAL_VERBOSE) {
    fprintf(stderr, "\n");
  }

  // Record the motif widths in the states.
  for (i_state = 0; i_state < num_states; i_state++) {
    if ((*the_hmm)->states[i_state].type == START_MOTIF_STATE ||
      (*the_hmm)->states[i_state].type == MID_MOTIF_STATE || 
      (*the_hmm)->states[i_state].type == END_MOTIF_STATE) {
      (*the_hmm)->states[i_state].w_motif = 
        get_array_item((*the_hmm)->states[i_state].i_motif, motif_widths);
    } else {
      // All other state types have width 1.
      (*the_hmm)->states[i_state].w_motif = 1;	// start, end, spacer
    }
  }
  free_array(motif_widths);

  // Record the number of motifs.
  (*the_hmm)->num_motifs = get_num_motifs(*the_hmm);

  /* Read the transition matrix. */
  read_mhmm_trans(model_file, num_states, (*the_hmm)->trans);
  assert(verify_trans_matrix(FALSE, num_states, (*the_hmm)->trans));

  fscanf(model_file, " End of MHMM");

  /* Compute the state-by-state incoming and outgoing transitions. */
  compute_ins_and_outs(*the_hmm, FALSE);

} // read_mhmm

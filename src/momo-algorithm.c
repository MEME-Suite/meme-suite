/********************************************************************
 * MOMO Portal
 ********************************************************************/

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "display.h"
#include "display_globals.h"
#include "dir.h"
#include "momo.h"
#include "momo-output.h"
#include "matrix.h"
#include "motif-in.h"
#include "motif-spec.h"
#include "seq-reader-from-fasta.h"
#include "binomial.h"
#include "meme.h"
#include "read_seq_file.h"
#include "momo-algorithm.h"

/* local variables */
#define DATA_HASH_SIZE 100003

/**
 * Using an array list of sequences (or hash table entries), creates and returns a count matrix.
 */
MATRIX_T* get_count_matrix(MATRIX_T* count,
                           ARRAYLST_T* sequences,
                           MOTIFX_STATUS_T** status,
                           MOMO_OPTIONS_T* options,
                           SUMMARY_T* summary) {
  int i;
  int j;
  
  BOOLEAN_T sequences_are_hash_entries = options->eliminate_repeats;
  const char* alph_letters = summary->alph_letters;
  
  if (!count) {
    count = allocate_matrix(options->width, strlen(alph_letters));
  }
  init_matrix(0.0, count);
  
  for (i = 0; i < arraylst_size(sequences); ++i) {
    if (!status || (*status)[i] == ACTIVE) {
      SEQ_T* seqobject = sequences_are_hash_entries ? hash_get_entry_value(arraylst_get(i, sequences)) : arraylst_get(i, sequences);
      char* raw_sequence = get_raw_sequence(seqobject);
      
      for (j = 0; j < options->width; j++) {
        if (strchr(alph_letters, raw_sequence[j])) {
          int aa_idx = strchr(alph_letters, raw_sequence[j]) - alph_letters;
          set_matrix_cell_defcheck(j, aa_idx, get_matrix_cell_defcheck(j, aa_idx, count) + 1.0, count);
        }
      }
    }
  }
  return count;
}

/**
 * Given a bg frequency matrix and a phospho count matrix, we will convert the bg
 * freq matrix into a binomial matrix. No reason to keep a bg freq matrix, so we will recycle.
 */
void convert_bg_freqs_to_binomial(MATRIX_T* phospho_count, MATRIX_T* bg_freqs, int num_phospho_seqs) {
  int i;
  int j;
  for (i = 0; i < get_num_rows(bg_freqs); ++i) {
    for (j = 0; j < get_num_cols(bg_freqs); ++j) {
      double p = get_matrix_cell_defcheck(i, j, bg_freqs);
      double cxj = get_matrix_cell_defcheck(i, j, phospho_count);
      int n = num_phospho_seqs;
      double log_value = log_betai(cxj, n-cxj+1, p);
      set_matrix_cell_defcheck(i, j, log_value, bg_freqs);
    }
  }
}


/**
 * Given a matrix, find the row idx and column idx of the minimum value
 */
void find_most_significant_within_matrix(MATRIX_T* binomial,
                                         MATRIX_T* phospho_count,
                                         int* row_idx,
                                         int* col_idx,
                                         double* lowest,
                                         MOMO_OPTIONS_T* options) {
  int i;
  int j;
  for (i = 0; i < get_num_rows(binomial); ++i) {
    for (j = 0; j < get_num_cols(binomial); ++j) {
      double binomial_value = get_matrix_cell_defcheck(i, j, binomial);
      double count_value = get_matrix_cell_defcheck(i, j, phospho_count);
      // 1. value cannot be nan/inf
      // 2. log(value) < log(options->score_threshold)
      // 3. value should not be the modified location
      if (i != options->width/2 && !isnan(binomial_value) && !isinf(binomial_value) && binomial_value < log(options->score_threshold) && count_value >= options->count_threshold) {
        if (binomial_value < *lowest || isnan(*lowest)) {
          *row_idx = i;
          *col_idx = j;
          *lowest = get_matrix_cell_defcheck(i, j, binomial);
        }
      }
      
    }
  }
}

/**
 * Remove sequences do not match a pattern from phospho and bg lists and update their respective count matrix
 */
void remove_sequences_and_update_matrix(char letter,
                                        int pos,
                                        ARRAYLST_T* seqs,
                                        MOTIFX_STATUS_T** status_array,
                                        int* num_active,
                                        MATRIX_T* count,
                                        SUMMARY_T* summary,
                                        MOMO_OPTIONS_T* options) {
  
  int i;
  const char* alph_letters = summary->alph_letters;
  
  // Look through phospho_seqs and remove sequences. Update phospho_seqs
  for (i = 0; i < arraylst_size(seqs); ++i) {
    char* curr_seq = get_raw_sequence((SEQ_T*) (options->eliminate_repeats ? hash_get_entry_value((HASH_TABLE_ENTRY*) arraylst_get(i, seqs)) : arraylst_get(i, seqs)));
    // For anything active that does not match the pattern, turn it inactive.
    MOTIFX_STATUS_T status = (*status_array)[i];
    if (status == ACTIVE && curr_seq[pos] != letter) {
      *num_active = *num_active - 1;
      (*status_array)[i] = INACTIVE;
    }
  }
  count = get_count_matrix(count, seqs, status_array, options, summary);
}

/**
 * Delete the active sequences and turn the inactive sequences to inactive.
 */
void delete_sequences(MOTIFX_STATUS_T** status_list, int size) {
  int i;
  for (i = 0; i < size; ++i) {
    MOTIFX_STATUS_T status = (*status_list)[i];
    if (status == ACTIVE) {
      (*status_list)[i] = DELETED;
    } else if (status == INACTIVE) {
      (*status_list)[i] = ACTIVE;
    }
  }
}

/**
 * Prints a matrix to the terminal. For debugging use.
 */
void print_matrix_to_terminal(MATRIX_T* matrix, MOMO_OPTIONS_T* options, SUMMARY_T* summary) {
  const char* alph_letters = summary->alph_letters;
  int i;
  int j;
  for (i = 0; i < options->width; i++) {
    for (j = 0; j < strlen(alph_letters); j++) {
      printf("%.10f\t", -log2(get_matrix_cell_defcheck(i, j, matrix)));
    }
    printf("\n");
  }
  printf("\n");
}

/**
 * Recursive function. While there is a significant position/residue pair, 
 * will update pattern and return a count matrix for this pattern.
 */
MATRIX_T* add_to_pattern(char* pattern,
                         ARRAYLST_T* phospho_seqs,
                         ARRAYLST_T* bg_seqs,
                         MOTIFX_STATUS_T** phospho_status,
                         MOTIFX_STATUS_T** bg_status,
                         int* num_active,
                         int* num_bg_active,
                         MATRIX_T* phospho_count,
                         MATRIX_T* bg_count,
                         double* motif_score,
                         SUMMARY_T* summary,
                         MOMO_OPTIONS_T* options) {
  int i;
  const char* alph_letters = summary->alph_letters;
  
  // Set binomial to bg count, normalize to frequencies, and then convert it into a binomial matrix
  MATRIX_T* binomial = duplicate_matrix(bg_count);	// at this point it is a bg count matrix
  normalize_rows(0.0, binomial);                    // at this point it is a bg freq matrix
  convert_bg_freqs_to_binomial(phospho_count, binomial, *num_active);
  
  // Find minimum, and update if passes thresholds.
  int row_idx = -1;
  int col_idx = -1;
  double minimum = NAN;
  find_most_significant_within_matrix(binomial, phospho_count, &row_idx, &col_idx, &minimum, options);
  
  // clean up binomial after usage.
  free_matrix(binomial);
  
  // If one of the position/residue pairs pass, update pattern and statuses, then try to add another character to the pattern.
  if (row_idx >= 0 && col_idx >= 0) {
    pattern[row_idx] = alph_letters[col_idx];
    *motif_score = *motif_score - (minimum / log(10));
    
    // remove sequences an update matrices for phospho and bg
    remove_sequences_and_update_matrix(alph_letters[col_idx],
                                       row_idx,
                                       phospho_seqs,
                                       phospho_status,
                                       num_active,
                                       phospho_count,
                                       summary,
                                       options);
    remove_sequences_and_update_matrix(alph_letters[col_idx],
                                       row_idx,
                                       bg_seqs,
                                       bg_status,
                                       num_bg_active,
                                       bg_count,
                                       summary,
                                       options);
    
    return add_to_pattern(pattern,
                          phospho_seqs,
                          bg_seqs,
                          phospho_status,
                          bg_status,
                          num_active,
                          num_bg_active,
                          phospho_count,
                          bg_count,
                          motif_score,
                          summary,
                          options);
  }
  return phospho_count;
}

/**
 * Recursive function. Creates and stores a motif using the motif-x
 * algorithm until no more are left.
 */
void create_motifx_motif(ARRAYLST_T* phospho_seqs,
                         ARRAYLST_T* bg_seqs,
                         MOTIFX_STATUS_T** phospho_status,
                         MOTIFX_STATUS_T** bg_status,
                         MATRIX_T* phospho_count,
                         MATRIX_T* bg_count,
                         int* num_active,
                         int* num_bg_active,
                         char* modname,
                         MOD_INFO_T* mod_info,
                         MOMO_OPTIONS_T* options,
                         SUMMARY_T* summary) {
  int i;
  int j;
  
  const char* alph_letters = summary->alph_letters;
  
  // Initialize pattern, sequence count, bg sequence count, and overall score for this motif.
  char* pattern = mm_malloc(options->width + 1);
  for (i = 0; i < options->width; ++i) {
    pattern[i] = 'X';
  }
  pattern[options->width] = '\0';
  int* num_active_copy = mm_malloc(sizeof(int));
  *num_active_copy = *num_active;
  int* num_bg_active_copy = mm_malloc(sizeof(int));
  *num_bg_active_copy = *num_bg_active;
  double* motif_score = mm_malloc(sizeof(double));
  *motif_score = 0;
  
  // Set the pattern, num active copy, num bg active copy, motif score, and get a count of the sequences
  MATRIX_T* result_count_matrix = add_to_pattern(pattern, phospho_seqs, bg_seqs, phospho_status, bg_status, num_active_copy, num_bg_active_copy, phospho_count, bg_count, motif_score, summary, options);
  
  // If any of the characters are not X, then we have found a pattern
  BOOLEAN_T found_pattern = FALSE;
  for (i = 0; i < options->width; ++i) {
    if (pattern[i] != 'X') {
      found_pattern = TRUE;
    }
  }
  
  // If there is a pattern, store the pattern and call create_motifx_motif again.
  if (found_pattern) {
    // fill out the rest of the pattern (e.g. if you have pattern ..ASAAA, and realize the actual pattern is A.ASAAA
    for (i = 0; i < options->width; i++) {
      for (j = 0; j < strlen(alph_letters); j++) {
        if ((int) get_matrix_cell_defcheck(i, j, result_count_matrix) == *num_active_copy) {
          pattern[i] = alph_letters[j];
        }
      }
    }
    
    // create the pattern name
    char* pattern_name = mm_malloc(strlen(pattern) + strlen(modname) + 3);
    pattern_name[0] = '\0';
    strncat(pattern_name, pattern, strlen(pattern)/2);
    strncat(pattern_name, "_", 1);
    strncat(pattern_name, modname, strlen(modname));
    strncat(pattern_name, "_", 1);
    strncat(pattern_name, pattern + strlen(pattern)/2 + 1, strlen(pattern)/2);
    
    // convert this count matrix into frequencies
    normalize_rows(0.0, result_count_matrix);
    
    // Store this motif
    MOTIF_INFO_T* motifinfo = mm_malloc(sizeof(MOTIF_INFO_T));
    MOTIF_T* motif = allocate_motif(pattern_name, "", summary->alph, result_count_matrix, NULL);
    set_motif_nsites(motif, *num_active_copy);
    motifinfo->motif = motif;
    motifinfo->seqs = arraylst_create();
    motifinfo->score = *motif_score;
    motifinfo->fg_match = *num_active_copy;
    motifinfo->fg_size = *num_active;
    motifinfo->bg_match = *num_bg_active_copy;
    motifinfo->bg_size = *num_bg_active;
    for (i = 0; i < arraylst_size(phospho_seqs); ++i) {
      MOTIFX_STATUS_T status = (*phospho_status)[i];
      if (status == ACTIVE) {
        SEQ_T* active_sequence = (options->eliminate_repeats) ? hash_get_entry_value(arraylst_get(i, phospho_seqs)) : arraylst_get(i, phospho_seqs);
        arraylst_add(get_raw_sequence(active_sequence), motifinfo->seqs);
      }
    }
    arraylst_add(motifinfo, mod_info->motifinfos);
    
    // delete the sequences from this motif. turn inactive into active.
    delete_sequences(phospho_status, arraylst_size(phospho_seqs));
    delete_sequences(bg_status, arraylst_size(bg_seqs));
    
    // update the count of number of actives
    *num_active = *num_active - *num_active_copy;
    *num_bg_active = *num_bg_active - *num_bg_active_copy;
    
    // recalculate phospho count and bg count.
    phospho_count = get_count_matrix(phospho_count, phospho_seqs, phospho_status, options, summary);
    bg_count = get_count_matrix(bg_count, bg_seqs, bg_status, options, summary);
    
    // free up space
    myfree(pattern);
    myfree(num_active_copy);
    myfree(num_bg_active_copy);
    myfree(motif_score);
    myfree(pattern_name);
    
    // try to create another motif.
    create_motifx_motif(phospho_seqs,
                        bg_seqs,
                        phospho_status,
                        bg_status,
                        phospho_count,
                        bg_count,
                        num_active,
                        num_bg_active,
                        modname,
                        mod_info,
                        options,
                        summary);
  }
  // free up space
  myfree(pattern);
  myfree(num_active_copy);
  myfree(num_bg_active_copy);
  myfree(motif_score);
}

/**
 * Initializes and returns a MOTIFX_STATUS_T array of the given size
 */
MOTIFX_STATUS_T* init_status_array(int size) {
  int i;
  MOTIFX_STATUS_T* result = (MOTIFX_STATUS_T*) mm_malloc(sizeof(MOTIFX_STATUS_T) * size);
  for (i = 0; i < size; ++i) {
    result[i] = ACTIVE;
  }
  return result;
}

/**
 * Creates a motif for a given mod using a simple frequency matrix.
 */
void create_simple_motif(SUMMARY_T* summary,
                         MOMO_OPTIONS_T* options,
                         MOD_INFO_T * mod_info) {
  int i;
  int j;
  
  const char* alph_letters = summary->alph_letters;
  
  // Create the frequency matrix
  MATRIX_T* freqs = NULL;
  freqs = get_count_matrix(freqs, mod_info->seq_list, NULL, options, summary);
  normalize_rows(0.0, freqs);
  
  // Create the motif
  MOTIF_INFO_T* motifinfo = mm_malloc(sizeof(MOTIF_INFO_T));
  motifinfo->motif = allocate_motif(mod_info->mod_name, "", summary->alph, freqs, NULL);
  motifinfo->seqs = arraylst_create();
  for (i = 0; i < arraylst_size(mod_info->seq_list); ++i) {
    SEQ_T* seqobject = options->eliminate_repeats ? hash_get_entry_value(arraylst_get(i, mod_info->seq_list)) : arraylst_get(i, mod_info->seq_list);
    arraylst_add(get_raw_sequence(seqobject), motifinfo->seqs);
  }
  motifinfo->fg_size = arraylst_size(mod_info->seq_list);
  arraylst_add(motifinfo, mod_info->motifinfos);
  
  // clean up
  free_matrix(freqs);
}

/**
 * Creates and stores a motifs using the motif-x
 * algorithm for a given mod until no more are left.
 */
void create_motifx_motifs(SUMMARY_T* summary,
                                 MOMO_OPTIONS_T* options,
                                 MOD_INFO_T * mod_info,
                                 SEQ_T** all_sequences,
                                 int num_sequences) {
  
  int i;
  ARRAYLST_T* phospho_seqs = mod_info->seq_list;
  ARRAYLST_T* bg_seqs = mod_info->bg_seq_list;
  
  // Initialize status
  MOTIFX_STATUS_T* phospho_status = init_status_array(arraylst_size(phospho_seqs));
  MOTIFX_STATUS_T* bg_status = init_status_array(arraylst_size(bg_seqs));
  
  // Initialize sequence counter. This contains the number of ACTIVE sequences in status
  int* num_active = mm_malloc(sizeof(int));
  int* num_bg_active = mm_malloc(sizeof(int));
  *num_active = arraylst_size(phospho_seqs);
  *num_bg_active = arraylst_size(bg_seqs);
  
  // Initialize count matrices
  MATRIX_T* phospho_count = NULL;
  MATRIX_T* bg_count = NULL;
  phospho_count = get_count_matrix(phospho_count, phospho_seqs, NULL, options, summary);
  bg_count = get_count_matrix(bg_count, bg_seqs, NULL, options, summary);
  
  // Recursively create motifs
  create_motifx_motif(phospho_seqs,
                      bg_seqs,
                      &phospho_status,
                      &bg_status,
                      phospho_count,
                      bg_count,
                      num_active,
                      num_bg_active,
                      mod_info->mod_name,
                      mod_info,
                      options,
                      summary);
  
  // Clean up
  myfree(num_active);
  myfree(num_bg_active);
  myfree(phospho_status);
  myfree(bg_status);
  free_matrix(phospho_count);
  free_matrix(bg_count);
}

/**************************************************************
 * DL CALCULATION 
 *************************************************************/

double compute_regexmotif_numbits(REGEX_MOTIF_T* regexmotif, MOMO_OPTIONS_T* options, SUMMARY_T* summary) {
  const char* alph_letters = summary->alph_letters;
  int i;
  double result = 0.0;
  result += options->width - 1; // number of bits to store conserved
  
  int num_conserved = 0; // number of bits to store residue representation
  for (i=0; i < options->width; ++i) {
    if (regexmotif->conserved[i]) {
      num_conserved++;
    }
  }
  result += num_conserved;
  // figure out residue representation
  for (i=0;i < num_conserved; ++i) {
    int residues_length = strlen(arraylst_get(i, regexmotif->residues));
    double binaryrep = (residues_length+1)*ceil(log(strlen(alph_letters))/log(2));
    double listrep = strlen(alph_letters);
    result += (binaryrep < listrep ? binaryrep : listrep);
  }
  return result;
}

char* regexmotif_to_string(REGEX_MOTIF_T* regexmotif, MOMO_OPTIONS_T* options) {
  int i;
  int idx = 0;
  int num_wild = 0;
  int num_single_residue = 0;
  int multi_residues_length = 0; // for each residue list with multi residues, the length + 2 ( to encode [])
  // figure out whether each pos is conserved or no
  for (i=0; i < options->width; ++i) {
    if (!(regexmotif->conserved[i])) {
      num_wild++;
    }
  }
  // figure out whether each pos has one residue or multiple residues
  for (i=0;i < options->width-num_wild; ++i) {
    if (strlen(arraylst_get(i,regexmotif->residues)) == 1) {
      num_single_residue++;
    } else {
      multi_residues_length += strlen(arraylst_get(idx,regexmotif->residues)) + 2;
      idx++;
    }
  }
  idx = 0;
  char* result = mm_malloc(num_wild + num_single_residue + multi_residues_length+1);
  result[0] = '\0';
  for (i = 0; i < options->width; ++i) {
    if (!(regexmotif->conserved[i])) {	// If wild
      if (i == options->width / 2) {
        strncat(result, "S", 1); // TODO: FIX THIS, this should be the central mod.
      } else {
        strncat(result, ".", 1);
      }
    } else {	// If conserved
      char* residues = arraylst_get(idx,regexmotif->residues);
      if (strlen(residues) == 1) {
        strncat(result, residues, 1);
      } else {
        strncat(result, "[", 1);
        strncat(result, residues, strlen(residues));
        strncat(result, "]", 1);
      }
      idx++;
    }
  }
  return result;
}

REGEX_MOTIF_T* init_regexmotif(int width) {
  int i;
  REGEX_MOTIF_T* regexmotif = mm_malloc(sizeof(REGEX_MOTIF_T));
  regexmotif->conserved = (BOOLEAN_T*) mm_malloc(sizeof(BOOLEAN_T)*(width));
  for (i = 0; i < width; ++i) {
    regexmotif->conserved[i] = false;
  }
  regexmotif->residues = NULL;
  return regexmotif;
}

double compute_peptides_dl(REGEX_MOTIF_T** regexmotifs, int max_motifs, MOMO_OPTIONS_T* options, SUMMARY_T* summary, MOD_INFO_T* modinfo) {
  const char* alph_letters = summary->alph_letters;
  int i;
  int j;
  int k;
  // we want to compute a dl for each peptide
  double result = 0.0;
  
  // background frequencies
  MATRIX_T* bg_freqs = NULL;
  bg_freqs = get_count_matrix(bg_freqs, modinfo->bg_seq_list, NULL, options, summary);
//  print_matrix_to_terminal(bg_freqs, options, summary);
  normalize_rows(0.0, bg_freqs);
//  print_matrix_to_terminal(bg_freqs, options, summary);
  
//  printf("size: %d\n", arraylst_size(modinfo->bg_seq_list));
  
  // number of motifs
  double num_motifs = 0.0;
  for (i = 0; i < max_motifs; ++i) {
    if (regexmotifs[i] != NULL) {
      num_motifs = num_motifs + 1.0;
    }
  }
  
  // for each peptide
  for (i = 0; i < arraylst_size(modinfo->seq_list); ++i) {
    SEQ_T* seq_object = (SEQ_T*) ((options->eliminate_repeats) ? hash_get_entry_value(arraylst_get(i, modinfo->seq_list)) : arraylst_get(i, modinfo->seq_list));
    char* sequence = get_raw_sequence(seq_object);
    // does this sequence contain motifs?
    result += 1.0;
    
    // which of the motifs are in this sequence?
    BOOLEAN has_motif = FALSE;
    
    BOOLEAN_T within_sequence[max_motifs];
    for (j = 0; j < max_motifs; ++j) {
      within_sequence[j] = FALSE;
      if (regexmotifs[j] != NULL) {
        BOOLEAN contains = TRUE;
        REGEX_MOTIF_T* currmotif = regexmotifs[j];
        int pos = 0;
        for (k = 0; k < strlen(sequence); ++k) {
          if (currmotif->conserved[k]) {
            if (!strchr(arraylst_get(pos, currmotif->residues), sequence[k])) {
              contains = FALSE;
            }
            pos++;
          }
        }
        within_sequence[j] = contains;
        if (contains) {
          has_motif = TRUE;
        }
      }
    }
    
    result += has_motif ? num_motifs : 0;
    
    // cost of each residue
    for (j = 0; j < options->width; ++j) {
      if (j != options->width / 2) {
        // figure out whether this position is represented by a motif or not
        BOOLEAN_T wild = TRUE;
        int minlength = -1.0;
        for (k = 0; k < max_motifs; ++k) {
          if (within_sequence[k] && regexmotifs[k]->conserved[j]) {
            ARRAYLST_T* residues = regexmotifs[k]->residues;
            int pos = 0;
            int l;
            for (l = 0; l < j; ++l) {
              if (regexmotifs[k]->conserved[l]) {
                pos++;
              }
            }
            char* residues_at_position = arraylst_get(pos,residues);
            if (wild) {
              wild = FALSE;
              minlength = strlen(residues_at_position);
            } else {
              minlength = strlen(residues_at_position) < minlength ? strlen(residues_at_position) : minlength;
            }
          }
        }
        if (wild) {
          if (strchr(alph_letters, sequence[j])) {
            result -= log(get_matrix_cell_defcheck(j, strchr(alph_letters, sequence[j]) - alph_letters, bg_freqs)) / log(2);
          } else {
            die("ERROR: could not find letter: %c\n", sequence[j]);
          }
        } else {
          result += log(minlength) / log(2);
        }
      }
    }
  }
  
/*  double dl2 = 0.0;
  // second attempt at peptide DL calcualtion.
  for (i = 0; i < arraylst_size(modinfo->seq_list); ++i) {
    char* seq = get_raw_sequence(hash_get_entry_value(arraylst_get(i, modinfo->seq_list)));
    printf("seq: %s\n", seq);
    for (j = 0; j < options->width; ++j) {
      if (j != options->width/2) {
        dl2 += -(log(get_matrix_cell_defcheck(j, strchr(alph_letters, seq[j]) - alph_letters, bg_freqs)) / log(2));
        printf("value: %f\n", -(log(get_matrix_cell_defcheck(j, strchr(alph_letters, seq[j]) - alph_letters, bg_freqs)) / log(2)));
      }
    }
  }
  
  printf("peptide DL: %f, dl2: %f\n", result, dl2);*/
  return result;
}

double computeMDL(REGEX_MOTIF_T** regexmotifs, int max_motifs, MOMO_OPTIONS_T* options, SUMMARY_T* summary, MOD_INFO_T* mod_entry) {
  int i;
  double log2k = 7.0; // ceil log2(100) where k always = 100 for in MoDL implementation for some reason
  double motifs_dl = 0.0;
  for (i = 0; i < max_motifs; ++i) {
    if (regexmotifs[i] != NULL) {
      motifs_dl += compute_regexmotif_numbits(regexmotifs[i], options, summary);
    }
  }
  double peptides_dl = compute_peptides_dl(regexmotifs, max_motifs, options, summary, mod_entry);
/*  for (i = 0; i < max_motifs; ++i) {
    if (regexmotifs[i] != NULL) {
      printf("%s\n", regexmotif_to_string(regexmotifs[i], options));
    }
  }
  printf("DL: %f\n", log2k + motifs_dl + peptides_dl);*/
  return log2k + motifs_dl + peptides_dl;
}

double countSequencesContainingMotif(REGEX_MOTIF_T** regexmotifs, int max_motifs, MOMO_OPTIONS_T* options, SUMMARY_T* summary, ARRAYLST_T* seq_list) {
  
  const char* alph_letters = summary->alph_letters;
  double result = 0.0;
  int i;
  int j;
  int k;
  
/*  printf("Motifs:\n");
  for (i = 0; i < max_motifs; ++i) {
    if (regexmotifs[i] != NULL) {
      printf("%s\n", regexmotif_to_string(regexmotifs[i], options));
    }
  }*/
  
  for (i = 0; i < arraylst_size(seq_list); ++i) {
    SEQ_T* seq_object = (SEQ_T*) ((options->eliminate_repeats) ? hash_get_entry_value(arraylst_get(i, seq_list)) : arraylst_get(i, seq_list));
    char* sequence = get_raw_sequence(seq_object);
    BOOLEAN_T contains_motif = FALSE;
    for (j = 0; j < max_motifs; ++j) {
      if (regexmotifs[j] != NULL) {
        BOOLEAN_T passes = TRUE;
        REGEX_MOTIF_T* motif = regexmotifs[j];
        BOOLEAN_T* conserved = motif->conserved;
        ARRAYLST_T* residues = motif->residues;
        int idx = 0;
        for (k = 0; k < options->width; ++k) {
          if (conserved[k]) {
//            printf("temp: %s\n", arraylst_get(idx, residues));
            if (!strchr(arraylst_get(idx, residues), sequence[k])) {
//              printf("false!\n");
              passes = FALSE;
            }
            idx++;
          }
        }
        if (passes) {
          contains_motif = TRUE;
//          printf("set contains_motif to true...\n");
        }
      }
    }
//    printf("sequence: %s, contains motif: %s\n", sequence, contains_motif ? "true" : "false");
    if (contains_motif) {
      result += 1.0;
    }
/*    if (skip_first && i == 100) {
      die("done");
    }*/
  }
  return result;
}

double computeUnknownFunction(REGEX_MOTIF_T** regexmotifs, int max_motifs, MOMO_OPTIONS_T* options, SUMMARY_T* summary, MOD_INFO_T* mod_entry) {
  const char* alph_letters = summary->alph_letters;
  
  double p = countSequencesContainingMotif(regexmotifs, max_motifs, options, summary, mod_entry->seq_list);
  double b = countSequencesContainingMotif(regexmotifs, max_motifs, options, summary, mod_entry->bg_seq_list);
  double n = 1.0 * arraylst_size(mod_entry->seq_list);
  double m = 1.0 * arraylst_size(mod_entry->bg_seq_list);
  
//  printf("p: %f, b: %f, n: %f, m: %f\n", p, b, n, m);

  return (p/n) - (b/m);
}

double estimateDL(REGEX_MOTIF_T** regexmotifs, int max_motifs, int number, int position,
                  char residue, MOMO_OPTIONS_T* options, SUMMARY_T* summary, MOD_INFO_T* mod_entry, BOOLEAN update) {
  int i;
  int j;
  const char* alph_letters = summary->alph_letters;
  REGEX_MOTIF_T** copy = mm_malloc(sizeof(REGEX_MOTIF_T*) * max_motifs);
  for (i = 0; i < max_motifs; ++i) {
    if (i != number) {
      copy[i] = regexmotifs[i];
    }
  }
  copy[number] = init_regexmotif(options->width);
  if (regexmotifs[number]) {
    int num1 = 0;
    int idx = 0;
    copy[number]->conserved[position] = TRUE;
    for (j = 0; j < options->width; ++j) {
      if (j != position) {
        copy[number]->conserved[j] = regexmotifs[number]->conserved[j];
      }
      if (copy[number]->conserved[j]) {
        num1++;
        if (j < position) {
          idx++;
        }
      }
    }
//    printf("here! num1: %d, size: %d, idx: %d\n", num1, arraylst_size(regexmotifs[number]->residues), idx);
    copy[number]->residues = arraylst_create();
    
    char* char_string = mm_malloc(strlen(alph_letters) + 1);
    char_string[0] = '\0';
    // if (num1 == length of arraylist), then insert. otherwise add
    if (num1 == arraylst_size(regexmotifs[number]->residues)) {
      strncat(char_string, arraylst_get(idx, regexmotifs[number]->residues), strlen(arraylst_get(idx, regexmotifs[number]->residues)));
    }
    if (!strchr(char_string, residue)) {
      int endidx = strlen(char_string);
      char_string[endidx] = residue;
      char_string[endidx+1] = '\0';
    }
    
    for (j = 0; j < idx; ++j) {
      arraylst_add(arraylst_get(j, regexmotifs[number]->residues), copy[number]->residues);
    }
    arraylst_add(char_string, copy[number]->residues);
    int startidx2 = (num1 == arraylst_size(regexmotifs[number]->residues)) ? idx + 1 : idx;
    for (j = startidx2; j < arraylst_size(regexmotifs[number]->residues); ++j) {
      arraylst_add(arraylst_get(j, regexmotifs[number]->residues), copy[number]->residues);
    }
    
  } else {
    copy[number]->conserved[position] = TRUE;
    copy[number]->residues = arraylst_create();
    char* char_string = mm_malloc(strlen(alph_letters) + 1);
    char_string[0] = residue;
    char_string[1] = '\0';
    arraylst_add(char_string, copy[number]->residues);
  }
  if (update) {
    regexmotifs[number] = copy[number];
  }
//  return computeMDL(copy, max_motifs, options, summary, mod_entry);
  return computeUnknownFunction(copy, max_motifs, options, summary, mod_entry);
}

void test(MOMO_OPTIONS_T* options, SUMMARY_T* summary, MOD_INFO_T * mod_entry) {
  
  const char* alph_letters = summary->alph_letters;
  int i;
  int j;
  int k;
  int max_motifs = 5;
  REGEX_MOTIF_T** regexmotifs = mm_malloc(sizeof(REGEX_MOTIF_T*) * max_motifs);
  for (i = 0; i < max_motifs; ++i) {
    regexmotifs[i] = NULL; // init_regexmotif(options->width);
  }
  
  BOOLEAN_T decrease = TRUE;
//  double currDL = computeMDL(regexmotifs, max_motifs, options, summary, mod_entry);
  double currDL = computeUnknownFunction(regexmotifs, max_motifs, options, summary, mod_entry);
  while (decrease) {
    // count the number of motifs
    int num_motifs = 0;
    for (i = 0; i < max_motifs; ++i) {
      if (regexmotifs[i] != NULL) {
        num_motifs++;
      }
    }
    
    double bestDL = currDL;
    int bestCluster = -1;
    int bestPosition = -1;
    char bestResidue = '\0';
    int num_motifs_to_search = num_motifs + 1 < max_motifs ? num_motifs + 1 : max_motifs;
    // add to old motifs
    for (i = 0; i < num_motifs_to_search; ++i) {
      for (j = 0; j < options->width; ++j) {
        for (k = 0; k < strlen(alph_letters); ++k) {
          if (j != options->width/2) {
            double estimate = estimateDL(regexmotifs, max_motifs, i, j, alph_letters[k], options, summary, mod_entry, FALSE);
//            printf("number: %d, position: %d, char: %c, dl: %f\n", i, j, alph_letters[k], estimate);
            if (estimate > bestDL) {
              bestDL = estimate;
              bestCluster = i;
              bestPosition = j;
              bestResidue = alph_letters[k];
            }
          }
        }
      }
    }
    
    if (bestDL > currDL) {
      double estimate = estimateDL(regexmotifs, max_motifs, bestCluster, bestPosition, bestResidue, options, summary, mod_entry, TRUE);
      for (i = 0; i < max_motifs; ++i) {
        if (regexmotifs[i] != NULL) {
          printf("%s\n", regexmotif_to_string(regexmotifs[i], options));
        }
      }
      printf("DL: %f\n", estimate);
      currDL = estimate;
    } else {
      decrease = FALSE;
    }
  }
  
/*  regexmotifs[0] = init_regexmotif(options->width);
  regexmotifs[0]->conserved[4] = TRUE;
  regexmotifs[0]->conserved[7] = TRUE;
  regexmotifs[0]->residues = arraylst_create();
  arraylst_add("LPQS", regexmotifs[0]->residues);
  arraylst_add("PQ", regexmotifs[0]->residues);

  regexmotifs[1] = init_regexmotif(options->width);
  regexmotifs[1]->conserved[7] = TRUE;
  regexmotifs[1]->residues = arraylst_create();
  arraylst_add("P", regexmotifs[1]->residues);*/
  
//  double dl = computeMDL(regexmotifs, max_motifs, options, summary, mod_entry);
  double dl = computeUnknownFunction(regexmotifs, max_motifs, options, summary, mod_entry);
//  double dl = estimateDL(regexmotifs, max_motifs, 0, 9, 'E', options, summary, mod_entry, update);
  for (i = 0; i < max_motifs; ++i) {
    if (regexmotifs[i] != NULL) {
      printf("%s\n", regexmotif_to_string(regexmotifs[i], options));
    }
  }
  printf("Final DL: %f\n", dl);
  
}

/**************************************************************
 * /end DL calculation
 *************************************************************/


/**
 * For each mod inside the mod table that passes all the
 * filters specified by the user, create a motif. This also
 * sets the number of (passing) mods/modtypes.
 */
void create_motifs(MOMO_OPTIONS_T* options,
                          SUMMARY_T* summary,
                          SEQ_T** all_sequences,
                          int num_sequences) {
  
  ALPH_T* alph = summary->alph;
  const char* alph_letters = summary->alph_letters;
  int i;
  
  // Get the mod table
  HASH_TABLE mod_table = summary->mod_table;
  ARRAYLST_T * mod_table_keys = summary->mod_table_keys;
  
  // Initialize statistic counters.
  unsigned long num_mods = 0;
  unsigned long num_types = 0;
  unsigned long pass_mods = 0;
  unsigned long pass_types = 0;
  
  // For each mod inside the mod table
  for (i = 0; i < arraylst_size(mod_table_keys); i++) {
    // Get the mod entry
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    mod_entry->mod_name = hash_get_entry_key(hash_entry);
    
    // Count the number of mods and mod types and add to overall counter
    unsigned long num_occurrences = mod_entry->mod_occurrences;
    num_mods += num_occurrences;
    num_types++;
    
    // For each passing mod, we will add to passing mod and mod type counter and create a motif
    unsigned long num_passing = arraylst_size(mod_entry->seq_list);
    if (num_passing >= options->min_occurrences) {
      // Increment counters
      pass_mods += num_passing;
      pass_types++;
      
      // Create motif
      if (options->algorithm == simple) {
        create_simple_motif(summary, options, mod_entry);
      } else if (options->algorithm == motifx) {
        create_motifx_motifs(summary, options, mod_entry, all_sequences, num_sequences);
        test(options, summary, mod_entry);
      }
    }
  }
  
  summary->num_mod = num_mods;
  summary->num_modtype = num_types;
  summary->num_mod_passing = pass_mods;
  summary->num_modtype_passing = pass_types;
}

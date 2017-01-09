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
#include "ceqlogo.h"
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
MATRIX_T* get_count_matrix(MATRIX_T* count, ARRAYLST_T* sequences, ARRAYLST_T* status, MOMO_OPTIONS_T options, const char* alph_letters, BOOLEAN_T sequences_are_hash_entries) {
  int i;
  int j;
  
  if (!count) {
    count = allocate_matrix(options.width, strlen(alph_letters));
  }
  init_matrix(0.0, count);
  
  for (i = 0; i < arraylst_size(sequences); ++i) {
    if (!status || *((STATUS_T*) arraylst_get(i, status)) == ACTIVE) {
      SEQ_T* seqobject = sequences_are_hash_entries ? hash_get_entry_value(arraylst_get(i, sequences)) : arraylst_get(i, sequences);
      char* raw_sequence = get_raw_sequence(seqobject);
      
      for (j = 0; j < options.width; j++) {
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
      //      double log_value = one_minus_binomial_cdf(get_matrix_cell_defcheck(i, j, bg_freqs), get_matrix_cell_defcheck(i, j, phospho_count), num_phospho_seqs);
      //      double log_value = binomial_log(get_matrix_cell_defcheck(i, j, phospho_count), num_phospho_seqs, get_matrix_cell_defcheck(i, j, bg_freqs));
      set_matrix_cell_defcheck(i, j, log_value, bg_freqs);
    }
  }
}


/**
 * Given a matrix, find the row idx and column idx of the minimum value
 */
void find_most_significant_within_matrix(MATRIX_T* binomial, MATRIX_T* phospho_count, int* row_idx, int* col_idx, double* lowest, MOMO_OPTIONS_T options) {
  int i;
  int j;
  for (i = 0; i < get_num_rows(binomial); ++i) {
    for (j = 0; j < get_num_cols(binomial); ++j) {
      double binomial_value = get_matrix_cell_defcheck(i, j, binomial);
      double count_value = get_matrix_cell_defcheck(i, j, phospho_count);
      // 1. value cannot be nan
      // 2. log(value) < log(options.score_threshold)
      // 3. value should not be th modified location
      //      printf("binomial value: %.12f, log comparison: %.12f, count value: %.12f, count threshold: %d\n", binomial_value, log(options.score_threshold), count_value, options.count_threshold);
      if (i != options.width/2 && !isnan(binomial_value) && !isinf(binomial_value) && binomial_value < log(options.score_threshold) && count_value >= options.count_threshold) {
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
void removeSequencesAndUpdateMatrices(char letter, int pos, ARRAYLST_T* phospho_seqs, ARRAYLST_T* bg_seqs, ARRAYLST_T* phospho_status, ARRAYLST_T* bg_status, int* num_active, int* num_bg_active, MATRIX_T* phospho_count, MATRIX_T* bg_count, const char* alph_letters, MOMO_OPTIONS_T options) {
  
  int i;
  // Look through phospho_seqs and remove sequences. Update phospho_seqs
  for (i = arraylst_size(phospho_seqs) - 1; i >= 0; --i) {
    char* currSeq = get_raw_sequence((SEQ_T*) (options.eliminate_repeats ? hash_get_entry_value((HASH_TABLE_ENTRY*) arraylst_get(i, phospho_seqs)) : arraylst_get(i, phospho_seqs)));
    
    // For anything active that does not match the pattern, turn it inactive.
    STATUS_T* active = (STATUS_T*) arraylst_get(i, phospho_status);
    
    if (*active == ACTIVE && currSeq[pos] != letter) {
      *num_active = *num_active - 1;
      *active = INACTIVE;
    }
  }
  
  phospho_count = get_count_matrix(phospho_count, phospho_seqs, phospho_status, options, alph_letters, options.eliminate_repeats);
  
  // Do the same with bg_seqs/bg_count
  for (i = arraylst_size(bg_seqs) - 1; i >= 0; --i) {
    char* currSeq = get_raw_sequence((SEQ_T*) (options.eliminate_repeats ? hash_get_entry_value((HASH_TABLE_ENTRY*) arraylst_get(i, bg_seqs)) : arraylst_get(i, bg_seqs)));
    // For anything active that does not match the pattern, turn it inactive.
    STATUS_T* active = (STATUS_T*) arraylst_get(i, bg_status);
    if (*active == ACTIVE && currSeq[pos] != letter) {
      *num_bg_active = *num_bg_active - 1;
      *active = INACTIVE;
    }
  }
  
  bg_count = get_count_matrix(bg_count, bg_seqs, bg_status, options, alph_letters, options.eliminate_repeats);
}

void printMatrix(MATRIX_T* matrix, MOMO_OPTIONS_T options, const char* alph_letters) {
  int k;
  int l;
  for (k = 0; k < options.width; k++) {
    for (l = 0; l < strlen(alph_letters); l++) {
      printf("%.10f\t", get_matrix_cell_defcheck(k, l, matrix));
    }
    printf("\n");
  }
  printf("\n");
}

// While there is a significant residue/position pair, will update pattern to motif and return a frequency matrix for this pattern.
MATRIX_T* add_to_pattern(char* pattern, ARRAYLST_T* phospho_seqs, ARRAYLST_T* bg_seqs, ARRAYLST_T* phospho_status, ARRAYLST_T* bg_status, int* num_active, int* num_bg_active, MATRIX_T* phospho_count, MATRIX_T* bg_count, double* motif_score, const char* alph_letters, MOMO_OPTIONS_T options) {
  int i;
  // Set binomial to bgFrequency and then convert it into a binomial matrix
  MATRIX_T* binomial = duplicate_matrix(bg_count);	// at this point it is a bg count matrix
  normalize_rows(0.0, binomial);				// at this point it is a bg freq matrix
  
  convert_bg_freqs_to_binomial(phospho_count, binomial, *num_active);
  
  // Find minimum, and update if passes thresholds.
  int row_idx = -1;
  int col_idx = -1;
  double minimum = NAN;
  find_most_significant_within_matrix(binomial, phospho_count, &row_idx, &col_idx, &minimum, options);
  
  if (row_idx >= 0 && col_idx >= 0) {
    pattern[row_idx] = alph_letters[col_idx];
    
    *motif_score = *motif_score - (minimum / log(10));
    
    removeSequencesAndUpdateMatrices(alph_letters[col_idx], row_idx, phospho_seqs, bg_seqs, phospho_status, bg_status, num_active, num_bg_active, phospho_count, bg_count, alph_letters, options);
    
    return add_to_pattern(pattern, phospho_seqs, bg_seqs, phospho_status, bg_status, num_active, num_bg_active, phospho_count, bg_count, motif_score, alph_letters, options);
  }
  return phospho_count;
}

// Recursively store any passing pattern + frequency matrix until no more are left.
void create_motifx_motif(ARRAYLST_T* phospho_seqs, ARRAYLST_T* bg_seqs, ARRAYLST_T* phospho_status, ARRAYLST_T* bg_status, MATRIX_T* phospho_count, MATRIX_T* bg_count, int* num_active, int* num_bg_active, char* modname, MOD_INFO_T* mod_info, const char* alph_letters, MOMO_OPTIONS_T options, SUMMARY_T* summary) {
  int i;
  int j;
  char* pattern = mm_malloc(options.width + 1);
  for (i = 0; i < options.width; ++i) {
    pattern[i] = 'X';
  }
  pattern[options.width] = '\0';
  
  int* num_active_copy = mm_malloc(sizeof(int));
  *num_active_copy = *num_active;
  
  int* num_bg_active_copy = mm_malloc(sizeof(int));
  *num_bg_active_copy = *num_bg_active;
  
  double* motif_score = mm_malloc(sizeof(double));
  *motif_score = 0;
  
  MATRIX_T* resultSeqs = add_to_pattern(pattern, phospho_seqs, bg_seqs, phospho_status, bg_status, num_active_copy, num_bg_active_copy, phospho_count, bg_count, motif_score, alph_letters, options);
  
  BOOLEAN_T found_pattern = FALSE;
  for (i = 0; i < options.width; ++i) {
    if (pattern[i] != 'X') {
      found_pattern = TRUE;
    }
  }
  if (found_pattern) {
    char* actual_pattern = mm_malloc(options.width + 1);
    for (i = 0; i < options.width; i++) {
      actual_pattern[i] = 'X';
    }
    actual_pattern[options.width] = '\0';
    for (i = 0; i < options.width; i++) {
      for (j = 0; j < strlen(alph_letters); j++) {
        if ((int) get_matrix_cell_defcheck(i, j, resultSeqs) == *num_active_copy) {
          actual_pattern[i] = alph_letters[j];
        }
      }
    }
    
    // create the pattern name
    char* pattern_name = mm_malloc(strlen(actual_pattern) + strlen(modname) + 3);
    pattern_name[0] = '\0';
    strncat(pattern_name, actual_pattern, strlen(actual_pattern)/2);
    strncat(pattern_name, "_", 1);
    strncat(pattern_name, modname, strlen(modname));
    strncat(pattern_name, "_", 1);
    strncat(pattern_name, actual_pattern + strlen(actual_pattern)/2 + 1, strlen(actual_pattern)/2);
    
    //    printf("score: %.12f final_pattern: %s foreground_matches: %d foreground_size: %d bg_matches: %d bg_size: %d\n", *motif_score, pattern_name, *num_active_copy, *num_active, *num_bg_active_copy, *num_bg_active);
    /*    for (i = 0; i < arraylst_size(phospho_status); ++i) {
     STATUS_T* status = (STATUS_T*) arraylst_get(i, phospho_status);
     if (*status == ACTIVE) {
     printf("%s\n", get_raw_sequence(hash_get_entry_value(arraylst_get(i, phospho_seqs))));
     }
     }*/
    //    printf("foreground match: %d, foreground size: %d, bg match: %d, bg size: %d, score: %.12f\n", *num_active_copy, *num_active, *num_bg_active_copy, *num_bg_active, *motif_score);
    
    // duplciate the frequency matrix.
    MATRIX_T* frequencies = duplicate_matrix(resultSeqs);
    // lets create a biomial matrix for this count matrix...
    //    MATRIX_T* bgScoreMatrix = get_count_matrix(bg_count, bg_seqs, NULL, options, alph_letters, FALSE);
    //    normalize_rows(0.0, bgScoreMatrix);
    //    convert_bg_freqs_to_binomial(frequencies, bgScoreMatrix, *num_active_copy);
    //    printf("num active: %d\n", *num_active_copy);
    //    printMatrix(frequencies, options, alph_letters);
    //    printMatrix(bgScoreMatrix, options, alph_letters);
    
    
    normalize_rows(0.0, frequencies);
    
    MOTIF_INFO_T* motifinfo = mm_malloc(sizeof(MOTIF_INFO_T));
    MOTIF_T* motif = allocate_motif(pattern_name, "", summary->alph, frequencies, NULL);
    set_motif_nsites(motif, *num_active_copy);
    motifinfo->motif = motif;
    motifinfo->seqs = arraylst_create();
    motifinfo->score = *motif_score;
    motifinfo->fg_match = *num_active_copy;
    motifinfo->fg_size = *num_active;
    motifinfo->bg_match = *num_bg_active_copy;
    motifinfo->bg_size = *num_bg_active;
    for (i = 0; i < arraylst_size(phospho_status); ++i) {
      STATUS_T* status = (STATUS_T*) arraylst_get(i, phospho_status);
      if (*status == ACTIVE) {
        arraylst_add(get_raw_sequence(hash_get_entry_value(arraylst_get(i, phospho_seqs))), motifinfo->seqs);
      }
    }
    arraylst_add(motifinfo, mod_info->motifinfos);
    
    char* motif_file = mm_malloc(strlen(options.output_dirname) + strlen(pattern_name) + 2);
    motif_file[0] = '\0';
    strncat(motif_file, options.output_dirname, strlen(options.output_dirname));
    strncat(motif_file, "/", 1);
    strncat(motif_file, pattern_name, strlen(pattern_name));
    CL_create1(motif, FALSE, FALSE, "MOMO", motif_file, FALSE, TRUE);
    //  arraylst_add(motif, mod_info->motifinfos);
    
    // Add this motif, remove sequences matching pattern, and search for more motifs
    //    add resultFreq to list of frequencies that will be made into motifs
    //    add a name for this motif. this will include both the pattern, and mod mass. will need to figure out how to represent this.
    
    // Remove inactive
    for (j = 0; j < arraylst_size(phospho_status); ++j) {
      STATUS_T* status = (STATUS_T*) arraylst_get(j, phospho_status);
      if (*status == ACTIVE) {
        *status = DELETED;
      } else if (*status == INACTIVE) {
        *status = ACTIVE;
      }
    }
    
    for (j = 0; j < arraylst_size(bg_status); ++j) {
      STATUS_T* status = (STATUS_T*) arraylst_get(j, bg_status);
      if (*status == ACTIVE) {
        *status = DELETED;
      } else if (*status == INACTIVE) {
        *status = ACTIVE;
      }
    }
    
    *num_active = *num_active - *num_active_copy;
    *num_bg_active = *num_bg_active - *num_bg_active_copy;
    
    phospho_count = get_count_matrix(phospho_count, phospho_seqs, phospho_status, options, alph_letters, options.eliminate_repeats);
    bg_count = get_count_matrix(bg_count, bg_seqs, bg_status, options, alph_letters, options.eliminate_repeats);
    create_motifx_motif(phospho_seqs, bg_seqs, phospho_status, bg_status, phospho_count, bg_count, num_active, num_bg_active, modname, mod_info, alph_letters, options, summary);
  }
}

/**
 * Sets the frequency matrix and creates a motif for a given mod.
 */
void create_simple_motif(SUMMARY_T* summary,
                                MOMO_OPTIONS_T options,
                                MOD_INFO_T * mod_info,
                                const char* alph_letters) {
  int i;
  int j;
  
  // Create the frequency matrix
  MATRIX_T* freqs = NULL;
  freqs = get_count_matrix(freqs, mod_info->seq_array, NULL, options, alph_letters, options.eliminate_repeats);
  
  normalize_rows(0.0, freqs);
  
  // Create the motif
  char* motif_file = mm_malloc(strlen(options.output_dirname) + strlen(mod_info->mod_name) + 2);
  motif_file[0] = '\0';
  strncat(motif_file, options.output_dirname, strlen(options.output_dirname));
  strncat(motif_file, "/", 1);
  strncat(motif_file, mod_info->mod_name, strlen(mod_info->mod_name));
  motif_file[strlen(options.output_dirname) + strlen(mod_info->mod_name) + 1] = '\0';
  
  MOTIF_INFO_T* motifinfo = mm_malloc(sizeof(MOTIF_INFO_T));
  MOTIF_T* motif = allocate_motif(mod_info->mod_name, "", summary->alph, freqs, NULL);
  motifinfo->motif = allocate_motif(mod_info->mod_name, "", summary->alph, freqs, NULL);
  motifinfo->seqs = arraylst_create();
  for (i = 0; i < arraylst_size(mod_info->seq_array); ++i) {
    SEQ_T* seqobject = options.eliminate_repeats ? hash_get_entry_value(arraylst_get(i, mod_info->seq_array)) : arraylst_get(i, mod_info->seq_array);
    arraylst_add(get_raw_sequence(seqobject), motifinfo->seqs);
  }
  motifinfo->fg_size = arraylst_size(mod_info->seq_array);
  
  arraylst_add(motifinfo, mod_info->motifinfos);
  CL_create1(motif, FALSE, FALSE, "MOMO", motif_file, FALSE, TRUE);
  
  // Cleanup
  //  destroy_motif(motif);
  //  myfree(motif_file);
}

void create_motifx_motifs(SUMMARY_T* summary,
                                 MOMO_OPTIONS_T options,
                                 MOD_INFO_T * mod_info,
                                 const char* alph_letters,
                                 SEQ_T** all_sequences,
                                 int num_sequences) {
  
  int i;
  ARRAYLST_T* phospho_seqs = mod_info->seq_array;
  ARRAYLST_T* bg_seqs = mod_info->bg_seq_array;
  
  // Boolean arraylists for whether sequence indices are active/inactive.
  ARRAYLST_T* phospho_status = arraylst_create();
  ARRAYLST_T* bg_status = arraylst_create();
  
  for (i = 0; i < arraylst_size(phospho_seqs); ++i) {
    BOOLEAN_T* status = mm_malloc(sizeof(STATUS_T));
    *status = ACTIVE;
    arraylst_add(status, phospho_status);
  }
  
  for (i = 0; i < arraylst_size(bg_seqs); ++i) {
    BOOLEAN_T* status = mm_malloc(sizeof(STATUS_T));
    *status = ACTIVE;
    arraylst_add(status, bg_status);
  }
  
  int* num_active = mm_malloc(sizeof(int));
  *num_active = arraylst_size(phospho_seqs);
  int* num_bg_active = mm_malloc(sizeof(int));
  *num_bg_active = arraylst_size(bg_seqs);
  
  // Initialize count matrices
  MATRIX_T* phospho_count = NULL;
  phospho_count = get_count_matrix(phospho_count, phospho_seqs, NULL, options, alph_letters, options.eliminate_repeats);
  MATRIX_T* bg_count = NULL;
  bg_count = get_count_matrix(bg_count, bg_seqs, NULL, options, alph_letters, options.eliminate_repeats);
  
  create_motifx_motif(phospho_seqs, bg_seqs, phospho_status, bg_status, phospho_count, bg_count, num_active, num_bg_active, mod_info->mod_name, mod_info, alph_letters, options, summary);
}

/**
 * For each mod inside the mod table that passes all the
 * filters specified by the user, create a motif.
 */
void create_motifs(MOMO_OPTIONS_T options,
                          SUMMARY_T* summary,
                          SEQ_T** all_sequences,
                          int num_sequences,
                          ALPH_T* alph,
                          const char* alph_letters) {
  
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
    unsigned long num_passing = arraylst_size(mod_entry->seq_array);
    if (num_passing >= options.min_occurrences) {
      // Increment counters
      pass_mods += num_passing;
      pass_types++;
      
      // Create motif
      if (options.algorithm == simple) {
        create_simple_motif(summary, options, mod_entry, alph_letters);
      } else if (options.algorithm == motifx) {
        create_motifx_motifs(summary, options, mod_entry, alph_letters, all_sequences, num_sequences);
      } /*else if (options.algorithm == meme) {
         char* arguments[] = {"meme", arraylst_get(0, options.psm_filenames), "-protein", "-oc", options.output_dirname, "-time", "18000", "-maxsize", "60000", "-mod", "zoops", "-nmotifs", options.nmotifs, "-minw", options.minw, "-maxw", options.maxw};
         meme_main(17, arguments, mod_entry->seq_array, options.width, options.eliminate_repeats);
         //      meme nbtPhospho.fasta -protein -oc meme_out -time 18000 -maxsize 60000 -mod zoops -nmotifs 5 -minw 6 -maxw 50
         exit(EXIT_SUCCESS);
         }*/
      
      // Store the png filename for the motif.
      /*      char * motif_file_name = mm_malloc(sizeof(hash_get_entry_key(hash_entry)) + 5);
       motif_file_name[0] = '\0';
       strncat(motif_file_name, hash_get_entry_key(hash_entry), strlen(hash_get_entry_key(hash_entry)));
       strncat(motif_file_name, ".png", 4);
       motif_file_name[strlen(hash_get_entry_key(hash_entry)) + 4] = '\0';
       mod_entry->motif_file_name = motif_file_name;*/
    }
  }
  
  summary->num_mod = num_mods;
  summary->num_modtype = num_types;
  summary->num_mod_passing = pass_mods;
  summary->num_modtype_passing = pass_types;
}

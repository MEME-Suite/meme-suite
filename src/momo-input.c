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
#include "fasta-io.h"
#include "momo.h"
#include "array-list.h"
#include "io.h"
#include "motif-in.h"
#include "motif-spec.h"
#include "seq-reader-from-fasta.h"
#include "read_seq_file.h"
#include "momo-input.h"

/* local variables */
#define DATA_HASH_SIZE 100003

/***********************************************************************
 Initialize mod info
 ***********************************************************************/
MOD_INFO_T* init_modinfo(MOMO_OPTIONS_T* options, SUMMARY_T* summary) {
  int i;
  const char* alph_letters = summary->alph_letters;
  
  MOD_INFO_T * modinfo = mm_malloc(sizeof(MOD_INFO_T));
  
  // Create and init an entry inside the mod table
  modinfo->mod_occurrences = 1;
  modinfo->seq_table = (options->eliminate_repeats) ? hash_create(DATA_HASH_SIZE) : NULL;
  modinfo->seq_list = arraylst_create();
  modinfo->motifinfos = arraylst_create();
  modinfo->amino_acids = (BOOLEAN_T*) mm_malloc(sizeof(BOOLEAN) * strlen(alph_letters));
  for (i = 0; i < strlen(alph_letters); ++i) {
    modinfo->amino_acids[i] = false;
  }
  modinfo->mod_name = NULL;
  modinfo->bg_seq_table = NULL;
  modinfo->bg_seq_list = NULL;
  
  return modinfo;
}

/***********************************************************************
 Clean up mod info
 ***********************************************************************/
void cleanup_modinfo(MOD_INFO_T* modinfo) {
  int i;
  // Each MOD_INFO_T contains: motifinfos, mod_name, mod_occurrences, seq_list/seq_table, bg_sequences, amino_acids
  
  // Free motifinfos
  // Each MOTIF_INFO_T contains: motif, seqs (these point to the inside the seq_list/seq_table)
  for (i = 0; i < arraylst_size(modinfo->motifinfos); ++i) {
    MOTIF_INFO_T* motifinfo = arraylst_get(i, modinfo->motifinfos);
    free_motif(motifinfo->motif);
    arraylst_destroy(NULL, motifinfo->seqs);
    myfree(motifinfo);
  }
  arraylst_destroy(NULL, modinfo->motifinfos);
  
  // Free sequences from seq_list/seq_table
  for (i = 0; i < arraylst_size(modinfo->seq_list); ++i) {
    free_seq(modinfo->seq_table == NULL ? arraylst_get(i, modinfo->seq_list) : hash_get_entry_value(arraylst_get(i, modinfo->seq_list)));
  }

  arraylst_destroy(NULL, modinfo->seq_list);
  if (modinfo->seq_table != NULL) {
    hash_destroy(modinfo->seq_table);
  }
  
  // clean up bg sequences
  if (modinfo->bg_seq_list != NULL) {
    for (i=0; i < arraylst_size(modinfo->bg_seq_list); ++i) {
      free_seq(modinfo->bg_seq_table == NULL ? arraylst_get(i, modinfo->bg_seq_list) : hash_get_entry_value(arraylst_get(i, modinfo->bg_seq_list)));
    }
    
    arraylst_destroy(NULL, modinfo->bg_seq_list);
    if (modinfo->bg_seq_table != NULL) {
      hash_destroy(modinfo->bg_seq_table);
    }
  }
  myfree(modinfo->amino_acids);
  myfree(modinfo);
}

/**
 * If a protein database is provided, we will parse the sequences
 */
void read_fasta_database_for_hash(MOMO_OPTIONS_T* options,
                                     SUMMARY_T* summary,
                                     SEQ_T*** all_sequences,
                                     int* num_sequences) {
  char* fasta_filename = options->protein_database_filename;
  FILETYPE_T bg_filetype = options->bg_filetype;
  ALPH_T* alph = summary->alph;
  
  if (fasta_filename && bg_filetype == fasta) {
    FILE *fasta_fp;
    fasta_fp = fopen(fasta_filename, "r");
    read_many_fastas(alph, fasta_fp, MAX_SEQ, num_sequences, all_sequences);
    fclose(fasta_fp);
  }
}

/**
 * Sets the O(1) lookup table. This hashes from every unique kmer within
 * the protein database to an arraylist of KMER_LOC_T objects.
 */
void create_hash_fasta_preprocess_table(MOMO_OPTIONS_T* options,
                                        SUMMARY_T* summary,
                                        SEQ_T** all_sequences,
                                        int num_sequences) {
  int i;
  int j;
  int k;
  
  if (options->hash_fasta && options->protein_database_filename) {
    HASH_TABLE hash_fasta_table = hash_create(DATA_HASH_SIZE);	// hash table of mods
    ARRAYLST_T * hash_fasta_table_keys = arraylst_create(); // hash table keys
    int hash_fasta_width = options->hash_fasta_width;
    char * kmer = mm_malloc(hash_fasta_width + 1);
    for (i = 0; i < num_sequences; i++) {
      char * raw_sequence = get_raw_sequence(all_sequences[i]);
      int raw_sequence_length = strlen(raw_sequence);
      for (j = 0; j < raw_sequence_length - hash_fasta_width + 1; ++j) {
        for (k = 0; k < hash_fasta_width; ++k) {
          kmer[k] = raw_sequence[k + j];
        }
        kmer[hash_fasta_width] = '\0';
        KMER_LOC_T * kmerloc = mm_malloc(sizeof(KMER_LOC_T));
        kmerloc->seqidx = i;
        kmerloc->kmeridx = j;
        if (!hash_lookup_str(kmer, hash_fasta_table)) {
          ARRAYLST_T * locations = arraylst_create();
          arraylst_add(kmerloc, locations);
          hash_insert_str_value(kmer, locations, hash_fasta_table);
          HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(kmer, hash_fasta_table);
          arraylst_add(hash_entry, hash_fasta_table_keys);
        } else {
          HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(kmer, hash_fasta_table);
          ARRAYLST_T * locations = hash_get_entry_value(hash_entry);
          arraylst_add(kmerloc, locations);
        }
      }
    }
    summary->hash_fasta_table = hash_fasta_table;
    summary->hash_fasta_table_keys = hash_fasta_table_keys;
    
    // Clean up
    myfree(kmer);
  }
}

/**
 * Returns whether the given value in the filter field passes
 * the filter threshold specified by the user
 */
BOOLEAN_T check_filter_threshold(char* value_str,
                                 MOMO_OPTIONS_T* options) {
  if (!options->filter) {
    return true;
  } else {
    FILTERTYPE_T filter_type = options->filter_type;
    double filter_threshold = options->filter_threshold;
    double value = atof(value_str);
    if (filter_type == le) {
      return (value <= filter_threshold);
    } else if (filter_type == lt) {
      return (value < filter_threshold);
    } else if (filter_type == eq) {
      return (value == filter_threshold);
    } else if (filter_type == gt) {
      return (value > filter_threshold);
    } else { // filter_type = ge
      return (value >= filter_threshold);
    }
  }
}

/**
 * Returns a kmer info object for a given mod.
 */
KMER_INFO_T* find_fasta(SUMMARY_T* summary,
                               MOMO_OPTIONS_T* options,
                               SEQ_T **all_sequences,
                               int num_sequences,
                               char* modless) {
  int i;
  KMER_INFO_T* kmerinfo = mm_malloc(sizeof(KMER_INFO_T));
  int hash_fasta_width = options->hash_fasta_width;
  char* result = NULL;
  HASH_TABLE hash_fasta_table = summary->hash_fasta_table;
  
  // Use the O(1) lookup table to find the location of the peptide within the protein database.
  // Returns a kmer info object if found.
  if (options->hash_fasta && options->protein_database_filename && strlen(modless) >= hash_fasta_width) {
    char* subseq = mm_malloc(hash_fasta_width + 1);
    strncpy(subseq, modless, hash_fasta_width);
    subseq[hash_fasta_width] = '\0';
    
    HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(subseq, hash_fasta_table);
    if (hash_entry) {
      ARRAYLST_T * firstlist = (ARRAYLST_T*) hash_get_entry_value(hash_entry);
      
      int arrayidx;
      for (arrayidx = 0; arrayidx < arraylst_size(firstlist); arrayidx++) {
        KMER_LOC_T* firstkmer = (KMER_LOC_T*) arraylst_get(arrayidx, firstlist);
        BOOLEAN_T correctkmer = TRUE;
        
        for (i = 1; i < strlen(modless) - hash_fasta_width + 1; ++i) {
          strncpy(subseq, modless + i, hash_fasta_width);
          subseq[hash_fasta_width] = '\0';
          hash_entry = hash_lookup_str(subseq, hash_fasta_table);
          if (hash_entry) {
            ARRAYLST_T * currlist = (ARRAYLST_T*) hash_get_entry_value(hash_entry);
            int j;
            BOOLEAN_T correct_next_kmer = FALSE;
            for (j = 0; j < arraylst_size(currlist); ++j) {
              KMER_LOC_T* kmer = (KMER_LOC_T*) arraylst_get(j, currlist);
              if (kmer->seqidx == firstkmer->seqidx || kmer->kmeridx == firstkmer->kmeridx + j) {
                correct_next_kmer = TRUE;
              }
            }
            if (!correct_next_kmer) {
              correctkmer = FALSE;
            }
          } else {
            correctkmer = FALSE;
          }
        }
        
        if (correctkmer) {
          kmerinfo->protein = get_raw_sequence(all_sequences[firstkmer->seqidx]);
          kmerinfo->peptide = kmerinfo->protein + firstkmer->kmeridx;
          myfree(subseq);
          return kmerinfo;
        }
      }
    }
    myfree(subseq);
  }
  
  // Use linear search to find the location of a peptide within
  // the protein database. Returns a kmer info object if found.
  for (i = 0; i < num_sequences; i++) {
    char* raw_sequence = get_raw_sequence(all_sequences[i]);
    result = strstr(raw_sequence, modless);
    if (result) {
      kmerinfo->protein = raw_sequence;
      kmerinfo->peptide = strstr(kmerinfo->protein, modless);
      return kmerinfo;
    }
  }
  
  // If no protein database is provided, or we cannot find the peptide
  // within the protein database, then we will simply use the peptide.
  kmerinfo->protein = modless;
  kmerinfo->peptide = kmerinfo->protein;
  return kmerinfo;
}

/* 
 Given a sequence and a central idx, we will change result to contain a peptide
 of the specified length. Note that this calls a mm_malloc, so you'll have to
 free result after use.
 */
char* create_kmer(char* sequence, int central_idx, int length) {
  int i;
  char* result = mm_malloc(length + 1);
  result[length] = '\0';
  for (i = 0; i < length; ++i) {
    int curr_idx = central_idx - (length / 2) + i; // start_idx + i
    if (curr_idx < 0 || curr_idx > strlen(sequence) - 1) {
      result[i] = 'X';
    } else {
      result[i] = sequence[curr_idx];
    }
  }
  return result;
}

/*
 Adds a kmer to a sequence list (and table if eliminate repeats) can refer to either bg or fg sequences
 */
void add_kmer_to_sequence_list(HASH_TABLE* seq_table, ARRAYLST_T** seq_list, char* sequence, int idx, MOMO_OPTIONS_T* options) {
  // Set up variables
  int motif_width = options->width;
  int eliminate_repeat_width = options->eliminate_repeat_width;
  
  // Create eliminate_repeat_str and motif_str. This is the mod
  // along with its flanking amino acids for the respective length.
  char* eliminate_repeat_str = create_kmer(sequence, idx, eliminate_repeat_width);
  char* motif_str = create_kmer(sequence, idx, motif_width);
  
  BOOLEAN_T contains_unknowns = strchr(motif_str, 'X');
  
  // Store the sequence.
  if (!(options->remove_unknowns && contains_unknowns)) {
    SEQ_T * newsequence = allocate_seq("tempname", "tempdescription", 0, motif_str);
    if (options->eliminate_repeats) {
      if (!hash_lookup_str(eliminate_repeat_str, *seq_table)) {
        hash_insert_str_value(eliminate_repeat_str, newsequence, *seq_table);
        HASH_TABLE_ENTRY* hash_entry = hash_lookup_str(eliminate_repeat_str, *seq_table);
        arraylst_add(hash_entry, *seq_list);
      } else {
        free_seq(newsequence);
      }
    } else {
      arraylst_add(newsequence, *seq_list);
    }
  }
  
  // Clean Up
  myfree(eliminate_repeat_str);
  myfree(motif_str);
}

/**
 * Add a single mod with its flanking amino acids to the mod table
 */
void add_mod_to_mod_table(HASH_TABLE mod_table,
                    char* modless,
                    int mod_index,
                    char* mod_name,
                    char* protein_id,
                    char* scan,
                    SEQ_T** all_sequences,
                    int num_sequences,
                    MOMO_OPTIONS_T* options,
                    SUMMARY_T* summary,
                    BOOLEAN_T passes_threshold) {
  int i;
  
  // Set up variables
  MOD_INFO_T * modinfo = hash_get_entry_value(hash_lookup_str(mod_name, mod_table));
  int motif_width = options->width;
  int eliminate_repeat_width = options->eliminate_repeat_width;
  
  // For this mod, we will create a kmerinfo object.
  KMER_INFO_T* kmerinfo = find_fasta(summary, options, all_sequences, num_sequences, modless);
  char* protein = kmerinfo->protein;
  int start_of_mod = strstr(protein, kmerinfo->peptide) - protein + mod_index;
  
  if (passes_threshold) {
    add_kmer_to_sequence_list(&modinfo->seq_table, &modinfo->seq_list, protein, start_of_mod, options);
  }
  
/*  int pos = start_of_mod - protein;
  int length = strlen(protein) - pos;
  
  // Create eliminate_repeat_str and motif_str. This is the mod
  // along with its flanking amino acids for the respective length.
  char * eliminate_repeat_str = mm_malloc(eliminate_repeat_width + 1);
  char * motif_str = mm_malloc(motif_width + 1);
  
  BOOLEAN_T add_sequence = TRUE;
  
  for (i = 0; i < eliminate_repeat_width; i++) {
    int idx = pos - ((eliminate_repeat_width / 2) - i);
    if (idx < 0 || idx > strlen(protein) - 1) {
      eliminate_repeat_str[i] = 'X';
    } else {
      eliminate_repeat_str[i] = protein[idx];
    }
  }
  eliminate_repeat_str[eliminate_repeat_width] = '\0';
  
  for (i = 0; i < motif_width; i++) {
    int idx = pos - ((motif_width / 2) - i);
    if (idx < 0 || idx > strlen(protein) - 1) {
      motif_str[i] = 'X';
      add_sequence = FALSE;
    } else {
      motif_str[i] = protein[idx];
    }
  }
  motif_str[motif_width] = '\0';
  
  // Store the sequence.
  if (!options->remove_unknowns || add_sequence) {
    SEQ_T * newsequence = allocate_seq("tempname", "tempdescription", 0, motif_str);
    if (options->eliminate_repeats) {
      if (!hash_lookup_str(eliminate_repeat_str, modinfo->seq_table) && passes_threshold) {
        hash_insert_str_value(eliminate_repeat_str, newsequence, modinfo->seq_table);
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(eliminate_repeat_str, modinfo->seq_table);
        arraylst_add(hash_entry, modinfo->seq_list);
      } else {
        free_seq(newsequence);
      }
    } else {
      if (passes_threshold) {
        arraylst_add(newsequence, modinfo->seq_list);
      }
    }
  }
  
  // Clean Up
  myfree(eliminate_repeat_str);
  myfree(motif_str);*/
  myfree(kmerinfo);
}

void parse_PSM_header(MOMO_OPTIONS_T* options, int* index_of_filter, int* index_of_sequence, int* index_of_scan, int* index_of_protein, FILE* fp, char** header, size_t* len) {
  int i = 0;
  
  getline(header, len, fp);            // read the first line, this should be the header
  *header = strtok(*header, "\n");          // strip new line
  
  char *token;
  token = strtok(*header, "\t");
  while(token != NULL) {
    if (strcmp(token, "sequence") == 0) {
      *index_of_sequence = i;
    }
    if (options->filter && strcmp(token, options->filter_field) == 0) {
      *index_of_filter = i;
    }
    if (strcmp(token, "scan") == 0) {
      *index_of_scan = i;
    }
    if (strcmp(token, "protein id") == 0) {
      *index_of_protein = i;
    }
    token = strtok(NULL, "\t");
    i++;
  }
  
  // ensure that input file has required columns
  if (*index_of_sequence == -1) {
    die("Could not find a sequence column inside the psm file.");
  }
  if (*index_of_scan == -1) {
    die("Could not find scan number inside the psm file.");
  }
  if (*index_of_protein == -1) {
    die("Could not find a protein id column inside the psm file.");
  }
  if (options->filter && *index_of_filter == -1) {
    die("Could not find the filter column inside the psm file.");
  }
}

void parse_PSM_bodyline(MOMO_OPTIONS_T* options, char** filter_value, char** sequence, char** scan, char** protein_id, int index_of_filter, int index_of_sequence, int index_of_scan, int index_of_protein, char* line) {
  char* token;
  token = strtok(line, "\t");
  int i = 0;
  while (token != NULL) {
    if (i == index_of_sequence) {
      *sequence = strdup(token);
    }
    if (i == index_of_scan) {
      *scan = strdup(token);
    }
    if (i == index_of_protein) {
      *protein_id = strdup(token);
    }
    if (options->filter && i == index_of_filter) {
      *filter_value = strdup(token);
    }
    token = strtok(NULL, "\t");
    i++;
  }
}

void parse_prealigned_bodyline(MOMO_OPTIONS_T* options, char** sequence, char* line) {
  if (!line || (line[0] == '>' && options->fg_filetype == fasta)) {
    *sequence = NULL;
  } else {
    if (strlen(line) != options->width) {
      die("Found a line with width != specified options width: %s. If specifying in phosphorylation sequences in prealigned or fasta, we assume that all sequences are centralized around a mod. Strlen: %d, but specified width is: %d", line, strlen(line), options->width);
    }
    *sequence = strdup(line);
  }
}

void get_prealigned_mod_array(ARRAYLST_T* mod_array, char** modless,  char* sequence) {
  *modless = strdup(sequence);
  char* mod = mm_malloc(2);
  mod[0] = sequence[strlen(sequence)/2];
  mod[1] = '\0';
  arraylst_put(strlen(sequence)/2, mod, mod_array);
}

void get_PSM_mod_array(ARRAYLST_T* mod_array, char** modless, char* sequence) {
  size_t seq_len = strlen(sequence);
  *modless = mm_malloc(seq_len + 1);
  *modless[0] = '\0';
  
  char* sequence_mod_copy = strdup(sequence);
  char* sequence_mod_iterator = sequence_mod_copy;
  char* ptr1 = strchr(sequence_mod_iterator, '[');
  char* ptr2 = strchr(sequence_mod_iterator, ']');
  
  // while mod has been found
  while (ptr1 && ptr2) {
    // find the length of the mod. For example, S[79.0] = 5 since we disregard the brackets.
    int mod_len = ptr2-ptr1;
    
    // create a copy of the mod
    char* mod = mm_malloc(mod_len + 1);
    strncpy(mod, ptr1-1, 1);
    strncpy(mod+1, ptr1+1, mod_len - 1);
    mod[mod_len] = '\0';
    
    // update the modless sequence
    strncat(*modless, sequence_mod_iterator, ptr1-sequence_mod_iterator);
    
    // store the mod at its proper index.
    arraylst_put(strlen(*modless) - 1, mod, mod_array);
    
    //update
    sequence_mod_iterator = ptr2+1;
    ptr1 = strchr(sequence_mod_iterator, '[');
    ptr2 = strchr(sequence_mod_iterator, ']');
  }
  // add the remaining amino acids to the end of modless
  strncat(*modless, sequence_mod_iterator, strlen(sequence_mod_iterator));
  
  myfree(sequence_mod_copy);
}

/**
 * For a given Peptide-Spectrum Match (PSM) file, we will add all the modifications
 * and respective flanking acid information into the mod table.
 */
void add_phospho_file_to_table(char* phospho_filename,
                                  MOMO_OPTIONS_T* options,
                                  SUMMARY_T* summary,
                                  SEQ_T** all_sequences,
                                  int num_sequences) {
  
  int i = 0;
  int j = 0;
  const char* alph_letters = summary->alph_letters;
  ALPH_T* alph = summary->alph;
  
  // open and prepare file for reading
  FILE* fp;
  char* line = NULL;
  size_t len = 0;
  ssize_t read;
  fp = fopen(phospho_filename, "r");
  if (fp == NULL) {
    die("Failed to read filename: %s", phospho_filename);
  }
  
  // parse header to find the indices of required data
  int index_of_filter = -1;           // the tab-delimited index of filter;
  int index_of_sequence = -1;         // the tab-delimited index of column sequence
  int index_of_scan = -1;             // the tab-delimited index of scan;
  int index_of_protein = -1;          // the tab-delimited index of protein id;

  if (options->fg_filetype == psm) {
    parse_PSM_header(options, &index_of_filter, &index_of_sequence, &index_of_scan, &index_of_protein, fp, &line, &len);
  }
  
  HASH_TABLE mod_table = summary->mod_table;
  ARRAYLST_T * mod_table_keys = summary->mod_table_keys;
  
  // for each body line (PSM) inside the file:
  while ((read = getline(&line, &len, fp)) != -1) {
    // strip new line and make a copy
    line = strtok(line, "\n");
    
    char* sequence = NULL;
    char* filter_value = NULL;
    
    // These are currently not used.
    char* scan = NULL;
    char* protein_id = NULL;
    
    if (options->fg_filetype == psm) {
      parse_PSM_bodyline(options, &filter_value, &sequence, &scan, &protein_id, index_of_filter, index_of_sequence, index_of_scan, index_of_protein, line);
    } else { // prealigned or prealigned fasta
      parse_prealigned_bodyline(options, &sequence, line);
    }
    
    // this means that this line does not have a sequence (e.g. fasta id lines)
    if (sequence == NULL) {
      continue;
    }
    
    // check whether or not this psm passes the filter threshold.
    BOOLEAN_T passes_threshold = options->fg_filetype == prealigned || options->fg_filetype == fasta || check_filter_threshold(filter_value, options);
    
    // NOTE: mod_name = X[mod_mass] when we create a mod per aminoacid + mod pair,
    // and simply [mod_mass] when we create a single mod per mass.
    
    // we will now create a modless version of sequence, while:
    // 1. update mod_table / mod_table_keys. This is a hash table
    // mapping from mod_name => MOD_INFO_T.
    // 2. create an arraylist: This stores the mod_name of mods that pass the threshold
    // at the index they are located inside the modless string.
    
    size_t seq_len = strlen(sequence);
    // This is supposed to store the locations of the mods within the sequence.
    ARRAYLST_T * mod_array = arraylst_create_sized(seq_len);
    for (i = 0; i < seq_len; i++) {
      arraylst_add(NULL, mod_array);
    }
    // modless sequence
    char* modless;
    
    // note that after we obtain the mods, we need to free them.
    if (options->fg_filetype == psm) {
      // sequence contains multiple mods
      get_PSM_mod_array(mod_array, &modless, sequence);
    } else { // fg_filetype = prealigned or fasta
      // sequence only contains a single mod
      get_prealigned_mod_array(mod_array, &modless, sequence);
    }
    
    // update the tables for each valid mod:
    for (i = 0; i < seq_len; i++) {
      char* mod = arraylst_get(i, mod_array);
      if (mod != NULL) {
        char* mod_name = (options->single_motif_per_mass) ? mod + 1 : mod; // e.g. 79.9 or S79.9
        HASH_TABLE_ENTRY* hash_entry = hash_lookup_str(mod_name, mod_table);
        // update the mod_table for each mod.
        if (!hash_entry) {
          MOD_INFO_T* newmodinfo = init_modinfo(options, summary);
          
          // we are adding an entry to the hash table
          hash_insert_str_value(mod_name, (void *) newmodinfo, mod_table);
          hash_entry = hash_lookup_str(mod_name, mod_table);
          arraylst_add(hash_entry, mod_table_keys);
        } else {
          // Update the entry within the mod info
          MOD_INFO_T * currmodinfo = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
          currmodinfo->mod_occurrences++;
        }
        // update the list of amino acids associated with this mod
        MOD_INFO_T * currmodinfo = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
        currmodinfo->amino_acids[strchr(alph_letters, mod[0]) - alph_letters] = true;
        
        // find the flanks of this mod and add it to the list of sequences associated with the mod name
        add_mod_to_mod_table(mod_table, modless, i, mod_name, protein_id, scan, all_sequences, num_sequences, options, summary, passes_threshold);
      }
    }
    
    // clean up
    arraylst_destroy(free, mod_array);
    myfree(modless);
    
    myfree(sequence);
    myfree(filter_value);
    
    // These are currently not used.
    myfree(scan);
    myfree(protein_id);
    
  }
  
  // clean up
  myfree(line);
  fclose(fp);
}

void add_phospho_files_to_table(MOMO_OPTIONS_T* options,
                                        SUMMARY_T* summary,
                                        SEQ_T** all_sequences,
                                        int num_sequences) {
  int i;
  for (i = 0; i < arraylst_size(options->phospho_filenames); ++i) {
      add_phospho_file_to_table((char*) arraylst_get(i, options->phospho_filenames), options, summary, all_sequences, num_sequences);
  }
}

void convert_sequence_array_into_background(MOMO_OPTIONS_T* options, SUMMARY_T* summary, SEQ_T** protein_database_sequences, int num_sequences) {
  int i;
  int j;
  int k;
  int mod_idx;
  
  if (options->algorithm == motifx) {
    // for each mod, we want to include a list of bg seqs
    ARRAYLST_T* mod_table_keys = summary->mod_table_keys;
    for (mod_idx = 0; mod_idx < arraylst_size(mod_table_keys); mod_idx++) {
      const char* alph_letters = summary->alph_letters;
      MOD_INFO_T* modinfo = hash_get_entry_value(arraylst_get(mod_idx, summary->mod_table_keys));
      BOOLEAN_T* amino_acids = modinfo->amino_acids;
      BOOLEAN_T sequences_are_hash_entries = options->eliminate_repeats;
      
      ARRAYLST_T* bg_seqs = arraylst_create();
      HASH_TABLE bg_table = hash_create(DATA_HASH_SIZE);
      
      for (i = 0; i < num_sequences; ++i) {
        char* protein = get_raw_sequence(protein_database_sequences[i]);
        for (j = 0; j < strlen(protein); ++j) {
          if (strchr(alph_letters, protein[j])) {
            int aa_idx = strchr(alph_letters, protein[j]) - alph_letters;
            if (amino_acids[aa_idx]) {
              BOOLEAN_T add_sequence = TRUE;
              
              int motifWidth = options->width;
              int eliminateRepeatWidth = options->eliminate_repeat_width;
              char* eliminate_repeat_str = mm_malloc(eliminateRepeatWidth + 1);
              char* motif_str = mm_malloc(motifWidth + 1);
              char* start_of_mod = protein + j;
              int pos = start_of_mod - protein;
              int length = strlen(protein) - pos;
              
              for (k = 0; k < motifWidth; k++) {
                int idx = pos - ((motifWidth / 2) - k);
                if (idx < 0 || idx > strlen(protein) - 1) {
                  motif_str[k] = 'X';
                  add_sequence = FALSE;
                } else {
                  motif_str[k] = protein[idx];
                }
              }
              motif_str[motifWidth] = '\0';
              
              for (k = 0; k < eliminateRepeatWidth; k++) {
                int idx = pos - ((eliminateRepeatWidth / 2) - k);
                if (idx < 0 || idx > strlen(protein) - 1) {
                  eliminate_repeat_str[k] = 'X';
                } else {
                  eliminate_repeat_str[k] = protein[idx];
                }
              }
              eliminate_repeat_str[eliminateRepeatWidth] = '\0';
              
              if (!options->remove_unknowns || add_sequence) {
                SEQ_T * newsequence = allocate_seq("tempname", "tempdescription", 0, motif_str);
                if (sequences_are_hash_entries) {
                  if (!hash_lookup_str(eliminate_repeat_str, bg_table)) {
                    hash_insert_str_value(eliminate_repeat_str, newsequence, bg_table);
                    arraylst_add(hash_lookup_str(eliminate_repeat_str, bg_table), bg_seqs);
                  } else {
                    // call free statements
                  }
                } else {
                  arraylst_add(newsequence, bg_seqs);
                }
              }
            }
          }
        }
      }
      modinfo->bg_seq_table = bg_table;
      modinfo->bg_seq_list = bg_seqs;
    }
  }
}

void read_prealigned_into_background(MOMO_OPTIONS_T* options, SUMMARY_T* summary) {
  int i;
  // open and prepare file for reading
  FILE* fp;
  char* line = NULL;
  size_t len = 0;
  ssize_t read;
  fp = fopen(options->protein_database_filename, "r");
  if (fp == NULL) {
    die("Failed to read filename: %s", options->protein_database_filename);
  }
  
  HASH_TABLE mod_table = summary->mod_table;
  ARRAYLST_T* mod_table_keys = summary->mod_table_keys;

  
  for (i = 0; i < arraylst_size(mod_table_keys); ++i) {
    MOD_INFO_T* modinfo = (MOD_INFO_T*) hash_get_entry_value(arraylst_get(i, mod_table_keys));
    
    ARRAYLST_T* bg_seqs = arraylst_create();
    HASH_TABLE bg_table = hash_create(DATA_HASH_SIZE);
    modinfo->bg_seq_table = bg_table;
    modinfo->bg_seq_list = bg_seqs;
  }
  
  const char* alph_letters = summary->alph_letters;
  
  // for each body line (PSM) inside the file:
  while ((read = getline(&line, &len, fp)) != -1) {
    // strip new line and make a copy
    line = strtok(line, "\n");
    
    char* sequence = NULL;
    parse_prealigned_bodyline(options, &sequence, line);
    
    char mod = sequence[options->width/2];
    
    for (i = 0; i < arraylst_size(mod_table_keys); ++i) {
      MOD_INFO_T* modinfo = (MOD_INFO_T*) hash_get_entry_value(arraylst_get(i, mod_table_keys));
      
      BOOLEAN_T* amino_acids = modinfo->amino_acids;
      int idx_of_mod_in_alph_letters = strchr(alph_letters, mod) - alph_letters;
      if (amino_acids[idx_of_mod_in_alph_letters] == TRUE) {
        add_kmer_to_sequence_list(&modinfo->bg_seq_table, &modinfo->bg_seq_list, sequence, options->width / 2, options);
      }
    }
    myfree(sequence);
  }
/*  int j;
  for (i = 0; i < arraylst_size(mod_table_keys); ++i) {
    MOD_INFO_T* modinfo = (MOD_INFO_T*) hash_get_entry_value(arraylst_get(i, mod_table_keys));
    
    ARRAYLST_T* bg_seqs = modinfo->bg_seq_list;
    HASH_TABLE bg_table = modinfo->bg_seq_table;
    
    for (j = 0; j < arraylst_size(bg_seqs); ++j) {
      printf("%s\n", get_raw_sequence(hash_get_entry_value(arraylst_get(j, bg_seqs))));
    }
    
  }*/
  
  // clean up
  myfree(line);
  fclose(fp);
}

/* */
void add_background_sequences_to_table(MOMO_OPTIONS_T* options, SUMMARY_T* summary, SEQ_T** protein_database_sequences, int num_sequences) {
  if (options->bg_filetype == fasta) {
    convert_sequence_array_into_background(options, summary, protein_database_sequences, num_sequences);
  } else { // bg_filetype == prealigned
    read_prealigned_into_background(options, summary);
  }
}

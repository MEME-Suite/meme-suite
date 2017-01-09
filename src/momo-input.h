#include "array-list.h"
#include "momo.h"

void set_protein_database_sequences(MOMO_OPTIONS_T* options,
                                    SUMMARY_T* summary,
                                    SEQ_T*** all_sequences,
                                    int* num_sequences);

void set_bg_seqs(SEQ_T** protein_database_sequences,
                 int num_sequences,
                 MOMO_OPTIONS_T* options,
                 SUMMARY_T* summary);

void create_hash_fasta(MOMO_OPTIONS_T options,
                              SUMMARY_T* summary,
                              SEQ_T** all_sequences,
                              int num_sequences);

void add_prealigned_file_to_table(char* psm_filename,
                                         MOMO_OPTIONS_T options,
                                         SUMMARY_T* summary,
                                         ALPH_T* alph,
                                         const char* alph_letters);

void add_PSM_file_to_table(char* psm_filename,
                                  MOMO_OPTIONS_T options,
                                  SUMMARY_T* summary,
                                  SEQ_T** all_sequences,
                                  int num_sequences,
                                  ALPH_T* alph,
                                  const char* alph_letters);

// Structure for hash_fasta. seqidx represents the index of the the sequence within the protein database. kmeridx
// represents the index of the kmer within the sequence.
typedef struct kmerloc {
  int seqidx;                                     // Index of within FASTA file
  int kmeridx;                                    // Index of the kmer within sequence
} KMER_LOC_T;

// Structure containing the results of searching up a peptide within
typedef struct kmerinfo {
  char * protein;                                 // pointer to the protein (if no protein database is specified,
  // then it will just point to the peptide)
  char * peptide;                                 // a pointer to the location within protein where the peptide starts
} KMER_INFO_T;
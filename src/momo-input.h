#include "array-list.h"
#include "momo.h"

void cleanup_modinfo(MOD_INFO_T* modinfo);

void read_protein_database_sequences(MOMO_OPTIONS_T* options,
                                    SUMMARY_T* summary,
                                    SEQ_T*** all_sequences,
                                    int* num_sequences);

void create_hash_fasta_preprocess_table(MOMO_OPTIONS_T* options,
                                        SUMMARY_T* summary,
                                        SEQ_T** all_sequences,
                                        int num_sequences);

void add_phosphorylation_files_to_table(MOMO_OPTIONS_T* options,
                                        SUMMARY_T* summary,
                                        SEQ_T** all_sequences,
                                        int num_sequences);

void add_background_sequences_to_table(MOMO_OPTIONS_T* options,
                 SUMMARY_T* summary,
                 SEQ_T** protein_database_sequences,
                 int num_sequences);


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
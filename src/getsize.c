/***********************************************************************
*                                                                      *
*       MEME
*       Copyright 1994--2014, The Regents of the University of California    *
*       Author: Timothy L. Bailey                                      *
*                                                                      *
***********************************************************************/
/* getsize.c */
/*      
        getsize <datafile> [options]

        Reads in a sequence file (Pearson/FASTA format).
        Prints the number of sequences, min L, max L, mean L, total residues
        and letters in alphabet used.

        Type "getsize" to see options.
*/
        
#include "alphabet.h"
#include "read_sequence.h"
#include "general.h"
#include "hash_table.h"
#include "utils.h"
#include "ushuffle.h"

// JIJ: the hash size was 100000 but I changed it to 100003 to make it prime
// as that should reduce hash collisions
#define DATA_HASH_SIZE 100003

VERBOSE_T verbosity = NORMAL_VERBOSE;

/**********************************************************************/
/*
        main 
*/
/**********************************************************************/

int main(
  int argc,
  char *argv[]
)
{
  long i, j, k, count;
  char *datafile = NULL;
  char *alphfile = NULL;
  FILE *data_file;
  int n_samples; 
  long max_slength, min_slength, length;
  char *sample_name, *id, *seq;
  int bfile = 0;                        // do not print bfile format
  BOOLEAN l_only = FALSE;               // do not print lengths only
  BOOLEAN print_duplicates = TRUE;      // print names of duplicates
  BOOLEAN print_frequencies = FALSE;    // do not print letter frequencies
  BOOLEAN print_table = FALSE;          // do not print frequencies table
  BOOLEAN xlate_dna = FALSE;            // do not translate DNA
  BOOLEAN print_codons = FALSE;         // do not print codon usage
  HASH_TABLE ht_seq_names;              // hash of dataset seq names
  double *codons;                       // counts of used codons
  double **alphabet;                    // counts of used letters (per frame)
  double *total_res;                    // total letters per frame
  char *letters = NULL;                 // string of used letters
  ALPH_T *alph = NULL;
  XLATE_T *xlate = NULL;
  ALPH_T *src_alph, *dest_alph;
  bool is_generic;
  int kmer = 0;
  int n_copies = 1;

  /* set name of command */
  argv[0] = "getsize";

  /* get the command line arguments */
  i = 1;
  DO_STANDARD_COMMAND_LINE(1,
    USAGE(<datafile> [options]);
    NON_SWITCH(1, \n\t<datafile>\t\tfile containing sequences in FASTA format\n,
      switch (i++) {
        case 1: datafile = _OPTION_; break;
        default: COMMAND_LINE_ERROR;
      });
    FLAG_OPTN(1, l, \t\t\tjust print the length of each sequence, 
      l_only = TRUE);
    FLAG_OPTN(1, nd, \t\t\tdo not print warnings about duplicate sequences,
      print_duplicates = FALSE);
    FLAG_OPTN(1, dna, \t\t\tprint dna frequencies in bfile format, bfile = 1);
    FLAG_OPTN(1, prot, \t\t\tprint protein frequencies in bfile format, 
      bfile = 2);
    FLAG_OPTN(1, f, \t\t\tprint letter frequencies, print_frequencies = TRUE);
    FLAG_OPTN(1, ft, \t\t\tprint letter frequencies as latex table, 
      print_table = TRUE);
    FLAG_OPTN(1, x, \t\t\ttranslate DNA in six frames, xlate_dna = TRUE);
    FLAG_OPTN(1, codons, \t\tprint frame0 codon usage (implies -f xlate_dna), 
      print_codons = xlate_dna = print_frequencies = TRUE);
    DATA_OPTN(1, alph, <alphabet file>, \tuse the specified alphabet, alphfile = _OPTION_); 
    DATA_OPTN(1, shuf, <k-let>, \t\tshuffle sequences preserving <k-let> frequencies, kmer = atoi(_OPTION_)); 
    DATA_OPTN(1, copies, <ncopies>, \tnumber of shuffled copies to make. WARNING: shuffling does not consider alphabet, n_copies = atoi(_OPTION_));
    USAGE(\n\tMeasure statistics of a FASTA file or (higher-order) shuffle its sequences.);
  )

  /* 
    Setup hashing function for encoding strings as integers.
    If translating from DNA to protein, input alphabet must be DNAB;
    otherwise it may be all 26 letters plus asterisk.
  */
  alph = NULL;
  src_alph = NULL;
  dest_alph = NULL;
  is_generic = false;
  if (xlate_dna) {
    xlate = xlate_dna2protein();
    src_alph = xlate_src_alph(xlate);
    dest_alph = xlate_dest_alph(xlate);
  } else if (bfile == 1) {                      /* get DNA frequencies */
    alph = alph_dna();
    src_alph = alph;
    dest_alph = alph;
  } else if (bfile == 2) {                      /* get PROT frequencies */
    alph = alph_protein();
    src_alph = alph;
    dest_alph = alph;
  } else if (alphfile != NULL) {
    alph = alph_load(alphfile, true);
    if (alph == NULL) exit(EXIT_FAILURE);
    src_alph = alph;
    dest_alph = alph;
  } else {
    alph = alph_generic("ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789*-.");
    src_alph = alph;
    dest_alph = alph;
    is_generic = true;
  }
  Resize(letters, MAXASCII, char);

  /* create a hash table of sequence names */
  ht_seq_names = hash_create(DATA_HASH_SIZE);

  /* open data file */
  if (datafile == NULL) {
    fprintf(stderr, "You must specify a data file or 'stdin'\n");
    exit(1);
  } else if ((strcmp(datafile, "stdin") == 0) || 
             (strcmp(datafile, "-") == 0)) {
    data_file = stdin;
  } else {
    data_file = fopen(datafile, "r");
    if (data_file == NULL) {
      fprintf(stderr, "Cannot open file '%s'\n", datafile);
      exit(1);
    }
  }

  // initialize counts of letters and codons used
  codons = NULL;
  if (xlate != NULL) {
    // work out how many frames
    count = xlate_src_nsyms(xlate) * (alph_has_complement(src_alph) ? 2 : 1);
    // initilize counts for each translated residue at each frame
    alphabet = mm_malloc(sizeof(double*) * count);
    for (i = 0; i < count; i++) {
      alphabet[i] = mm_malloc(sizeof(double) * (alph_size_full(dest_alph) + 1));
      for (j = 0; j <= alph_size_full(dest_alph); j++) alphabet[i][j] = 0;
    }
    // initilize counts for the total count of translated residues for each frame
    total_res = mm_malloc(sizeof(double) * count);
    for (i = 0; i < count; i++) total_res[i] = 0;
    // initilize counts for the frame 0 residue sets
    count = pow(alph_size_full(src_alph) + 1, xlate_src_nsyms(xlate));
    codons = mm_malloc(sizeof(double) * count);
    for (i = 0; i < count; i++) codons[i] = 0;
  } else {
    // when not translating there is only one frame
    // initilize counts for each residue
    alphabet = mm_malloc(sizeof(double*));
    alphabet[0] = mm_malloc(sizeof(double) * (alph_size_full(alph) + 1));
    for (j = 0; j <= alph_size_full(alph); j++) alphabet[0][j] = 0;
    // initilize counts for the total count of residue
    total_res = mm_malloc(sizeof(double));
    total_res[0] = 0;
  }

  /* initialize maximum length of sequences */
  max_slength = 0;
  min_slength = 10000000;

  n_samples = 0;                        /* no samples yet */
  unsigned long seed = 0; 
  srandom(seed);
  set_randfunc((randfunc_t) random);
  int pad = log(n_copies)/log(10) + 1;

  while (read_sequence(src_alph, data_file, &sample_name, &id, &seq, &length)) {
    /* Skip weights */
    if (strcmp(sample_name, "WEIGHTS")==0) continue;

    if (kmer > 0) {
      // Create space for shuffled copy of sequence.
      char *shuf = NULL;
      Resize(shuf, length+1, char);
      shuf[length] = '\0';
      ushuffle1(seq, length, kmer);     
      int i_copy;
      for (i_copy=0; i_copy<n_copies; i_copy++) {
        // Create the new sample name.
        char *name = NULL;
        Resize(name, strlen(sample_name) + pad + 14, char);
        sprintf(name, "%s_shuf_%d", sample_name, i_copy);
        //printf(">%s\n%s\n", sample_name, seq);
        // Create a shuffled copy of the sequence.
        ushuffle2(shuf);
        printf(">%s\n%s\n", name, shuf);
        myfree(name);
      } // copies
      continue;
    }    

    if (print_duplicates) { /* ignore duplicate (same sample name) sequences */
      if (hash_lookup_str(sample_name, ht_seq_names) != NULL) {
        fprintf(stderr, "Duplicate sequence: %s.\n", 
          sample_name);
        /* free up unneeded space */
        myfree(sample_name);
        myfree(id);
        myfree(seq);
        continue;
      }
      hash_insert_str(sample_name, ht_seq_names);       /* put name in table */
    } else {
      myfree(sample_name);
    }

    /*
       Count letters used in sequence.
    */
    if (!l_only) { 
      if (xlate != NULL) { // translate 
        int end = length - (xlate_src_nsyms(xlate) - 1);
        int strands = (alph_has_complement(xlate_src_alph(xlate)) ? 2 : 1);
        for (i = 0; i < strands; i++) { // positive then negative strands
          if (i) invcomp_seq(xlate_src_alph(xlate), seq, length); // negative strand
          for (j = 0; j < xlate_src_nsyms(xlate); j++) { // frame
            int f = j + (xlate_src_nsyms(xlate) * i);
            for (k = j; k < end; k += xlate_src_nsyms(xlate)) {
              // convert the sequence into index for translation
              int codon_pos = xlate_pos(xlate, false, seq+k);
              alphabet[f][xlate_index2(xlate, codon_pos) + 1]++;
              total_res[f]++;
              if (print_codons && f == 0) { // frame 0
                codons[codon_pos]++;
              }
            }
          } // frame
        } // strand
      } else { // don't translate
        for (i = 0; i < length; i++) alphabet[0][alph_index(alph, seq[i]) + 1]++;
        total_res[0] += length;
      } // xlate_dna
    } // !l_only

    /* free up unneeded space */
    myfree(id);
    myfree(seq);

    /* record maximum length of actual sequences */
    max_slength = MAX(length, max_slength);
    min_slength = MIN(length, min_slength);

    if (l_only) printf("%ld\n", length);

    n_samples++;                                /* number of non-duplicate sequences */
    if (print_frequencies && n_samples%1000 == 0) fprintf(stderr, "%d\r", n_samples);
  } /* read_sequence */

  // Done if shuffling.
  if (kmer > 0) return(0);

  /* print results */
  if (!l_only) {

    /* make string of letters used */
    if (xlate != NULL) {
      // calculate frame count
      count = xlate_src_nsyms(xlate) * (alph_has_complement(src_alph) ? 2 : 1);
      for (i = 1, j = 0; i <= alph_size_full(dest_alph); i++) {
        for (k = 0; k < count; k++) {
          if (alphabet[k][i]) {
            letters[j++] = alph_char(dest_alph, i - 1);
            break;
          }
        }
      }
      letters[j] = '\0';
    } else {
      for (i = 1, j = 0; i <= alph_size_full(alph); i++) {
        if (alphabet[0][i]) {
          letters[j++] = alph_char(alph, i - 1);
        }
      }
      letters[j] = '\0';
    }

    if (!bfile) {
      printf("%d %ld %ld %10.1f %.0f %s\n", n_samples, min_slength, max_slength,
        total_res[0]/n_samples, total_res[0], letters);
    }

    /*
      Print frequencies in bfile format
    */
    if (bfile) {
      double tot; // total for core letters
      printf("# 0-order Markov frequencies from file %s\n", datafile);
      for (i = 0, tot = 0; i < alph_size_core(dest_alph); i++) {
        tot += alphabet[0][i + 1];
      }
      for (i = 0; i < alph_size_core(dest_alph); i++) {                       /* letter */
        double freq;
        freq = tot ? alphabet[0][i + 1] / tot : 0;
        printf("%c %.3e\n", alph_char(dest_alph, i), freq);
      }
    }

    /*
      Print letter frequencies as C arrays.
    */
    if (print_frequencies) {
      int nframes;
      if (xlate != NULL) {
        nframes = xlate_src_nsyms(xlate) * (alph_has_complement(src_alph) ? 2 : 1);
      } else {
        nframes = 1;
      }
      for (i = 0; i < nframes; i++) {                       /* frame */
        if (nframes) {
          printf("  double frame%ld[] = {\n", i);
        } else {
          printf("  double freq[] = {\n");
        }
        if (is_generic) {
          for (j = 0; letters[j]; j++) { // letters used
            char c = letters[j]; // letter
            int k = alph_index(dest_alph, c); // index
            printf("  %11.8f /* %c */,\n", alphabet[i][k + 1] / total_res[i], c);
          }
        } else {
          for (j = 0; j < alph_size_core(dest_alph); j++) {
            printf("  %11.8f /* %c */,\n", alphabet[i][j + 1] / total_res[i], alph_char(dest_alph, j));
          }
        }
        printf("  };\n");
      } /* frame */
      if (print_codons) {
        int *indexes;
        char *codon;
        indexes = mm_malloc(sizeof(int) * xlate_src_nsyms(xlate));
        codon = mm_malloc(sizeof(int) * (xlate_src_nsyms(xlate) + 1));
        for (i = 0; i < xlate_src_nsyms(xlate); i++) {
          indexes[i] = 0;
          codon[i] = alph_char(src_alph, 0);
        }
        codon[xlate_src_nsyms(xlate)] = '\0';
        printf("  double fcodon[] = {\n");              /* start C array */
        while (i >= 0) {
          printf("  %11.8f /* %s */,\n", 
              codons[xlate_pos(xlate, false, codon)]/total_res[0], codon);
          // increment
          for (i = xlate_src_nsyms(xlate) - 1; i >= 0; i--) {
            indexes[i]++;
            if (indexes[i] < alph_size_core(src_alph)) {
              codon[i] = alph_char(src_alph, indexes[i]);
              break;
            }
            indexes[i] = 0;
            codon[i] = alph_char(src_alph, 0);
          }
        }
        printf("  };\n");
      } /* print_codons */
    } /* print_frequencies */

    /*
      Print letter frequencies as latex table.
    */
    if (print_table) {
      ARRAY_T *freqs;
      int nframes; // number of frames
      if (xlate != NULL) {
        nframes = xlate_src_nsyms(xlate) * (alph_has_complement(src_alph) ? 2 : 1);
        freqs = get_nrdb_frequencies(dest_alph, NULL);
        calc_ambigs(dest_alph, false, freqs);
      } else {
        dest_alph = alph;
        nframes = 1;
        freqs = NULL;
      }
      for (j = 0; letters[j]; j++) { // letters used
        char c;
        int k;
        c = letters[j]; // letter
        k = alph_index(dest_alph, c); // index
        if (xlate_dna) {
          printf("%c & %7.4f", c, get_array_item(k, freqs));
        } else {
          printf("%c", c);
        }
        for (i = 0; i < nframes; i++) {                     /* frame */
          printf(" & %7.4f", alphabet[i][k + 1] / total_res[i]);
        } /* frame */
        printf(" \\\\\n");
      } /* letters used */
      free_array(freqs);
    } /* print_table */
  }

  return(0); 
} /* getsize */


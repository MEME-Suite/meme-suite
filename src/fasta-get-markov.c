#include <errno.h>
#include <getopt.h>
#include <inttypes.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BAD -1
#define SPECIAL -2
#define NEWLINE -3
#define WHITESPACE -4

int ALEN_DNA = 4;
int ALEN_PROT = 20;
char * ALPHA_DNA[] = {"Aa", "Cc", "Gg", "TtUu"};
char * ALPHA_PROT[] = {"Aa", "Cc", "Dd", "Ee", "Ff", "Gg", "Hh",
  "Ii", "Kk", "Ll", "Mm", "Nn", "Pp", "Qq", "Rr", "Ss", "Tt", "Vv", "Ww", "Yy"};
char * SPECIAL_DNA = "RrYyKkMmSsWwBbDdHhVvNnXx-";
// note that O (Pyrrolysine) and U (Selenocysteine) are not supported by
// MEME so I treat them as special characters 
char * SPECIAL_PROT = "OoUuBbZzXx*-";

int8_t ALPHA_RC_DNA[] = {3, 2, 1, 0};


typedef struct fmkv_options {
  char* fasta;
  char* bg;
  int order;
  double pseudo;
  bool prot;
  bool norc;
  bool status;
  int alen; // number of entries in the alphabet
  char **alpha; // array of strings, each string contains all the different symbols for one letter
  char *special; // string containing valid special characters
  int8_t *alpha_rc;
} FMKV_OPTIONS_T;

typedef struct fmkv_count FMKV_COUNT_T;

struct fmkv_count {
  int64_t count;
  FMKV_COUNT_T *letters;
};

typedef struct fmkv_stats {
  int64_t total_seqs;
  int64_t total_slen;
  int64_t slen_min;
  int64_t slen_max;
  FMKV_COUNT_T *letters;
  int64_t *totals; // totals for order groupings
} FMKV_STATS_T;

typedef struct fmkv_state FMKV_STATE_T;

struct fmkv_state {
  bool nl;
  bool bad;
  int64_t slen;
  size_t (*routine)(FMKV_OPTIONS_T*, FMKV_STATS_T*, FMKV_STATE_T*, char*, size_t);
  int8_t hasher[128];
  FMKV_COUNT_T **history; // pointers into the hierarchical letter counts, this is a circular buffer
  int oldest; // history entry to overwrite next
};

static void cleanup_options(FMKV_OPTIONS_T *options) {
}

static void cleanup_counts(int alen, FMKV_COUNT_T *counts) {
  FMKV_COUNT_T *count;
  int i;
  for (i = 0; i < alen; i++) {
    count = counts+i;
    if (count->letters != NULL) {
      cleanup_counts(alen, count->letters);
    }
  }
  free(counts);
}

static void cleanup_stats(FMKV_OPTIONS_T *options, FMKV_STATS_T *stats) {
  free(stats->totals);
  cleanup_counts(options->alen, stats->letters);
}

static void usage(FMKV_OPTIONS_T *options, char *format, ...) {
  va_list argp;

  char *usage = 
    "Usage:\n"
    "    fasta-get-markov [options] [sequence file] [background file]\n\n"
    "Options:\n"
    "    [-m <order>]        order of Markov model to use; default 0\n\n"
    "    [-p]                use protein alphabet; default: use DNA alphabet\n\n"
    "    [-norc]             do not combine forward and reverse complement freqs;\n"
    "                        this is highly recommended for RNA sequences.\n\n"
    "    [-pseudo <count>]   pseudocount added to avoid probabilities of zero;\n"
    "                        default: use a pseudocount of 0.1 .\n\n"
    "    [-nostatus]         do not print constant status messages.\n\n"
    "    [-help]             display this help message.\n\n"
    "    Estimate a Markov model from a FASTA file of sequences.\n\n"
    "    Converts U to T for DNA alphabet for use with RNA sequences.\n"
    "    Skips tuples containing ambiguous characters.\n"
    "    Combines both strands of DNA unless -norc is set.\n\n"
    "    Reads standard input if a sequence file is not specified.\n"
    "    Writes standard output if a background file is not specified.\n\n";

  if (format) {
    va_start(argp, format);
    vfprintf(stderr, format, argp);
    va_end(argp);
    fprintf(stderr, "\n");
    fputs(usage, stderr);
    fflush(stderr);
  } else {
    puts(usage);
  }
  cleanup_options(options);
  if (format) exit(EXIT_FAILURE);
  exit(EXIT_SUCCESS);
}

#define MRKV 0
#define PROT 1
#define NORC 2
#define PSDO 3
#define NSTA 4
#define HELP 5
static void process_arguments(FMKV_OPTIONS_T *options, int argc, char **argv) {
  struct option fmkv_options[] = {
    {"m", required_argument, NULL, MRKV},
    {"p", no_argument, NULL, PROT},
    {"norc", no_argument, NULL, NORC},
    {"pseudo", required_argument, NULL, PSDO},
    {"nostatus", no_argument, NULL, NSTA},
    {"help", no_argument, NULL, HELP},
    {NULL, 0, NULL, 0} //boundary indicator
  };
  bool bad_argument = false;

  options->bg = "-";
  options->fasta = "-";
  options->order = 0;
  options->pseudo = 0.1;
  options->prot = false;
  options->norc = false;
  options->status = true;

  while (1) {
    int opt = getopt_long_only(argc, argv, "", fmkv_options, NULL);
    if (opt == -1) break;
    switch (opt) {
      case MRKV: //-m <order>
        options->order = atoi(optarg);
        break;
      case PROT: //-p
        options->prot = true;
        break;
      case NORC: //-norc
        options->norc = true;
        break;
      case PSDO: //-pseudo <count>
        options->pseudo = strtod(optarg, NULL);
        break;
      case NSTA: //-nostatus
        options->status = false;
        break;
      case HELP: //-help
        usage(options, NULL); // does not return
      case '?':           //unrecognised or ambiguous argument
        bad_argument = true;
    }
  }
  if (bad_argument) usage(options, "One or more unknown or ambiguous options were supplied.");

  if (options->order < 0) usage(options, "Model order can not be less than zero.");
  if (options->order > 4) usage(options, "Model order > 4 is unsupported.");
  if (options->pseudo < 0) usage(options, "Pseudo-count must be positive.");

  if (optind < argc) options->fasta = argv[optind++];
  if (optind < argc) options->bg = argv[optind++];

  if (options->prot) {
    options->alen = ALEN_PROT;
    options->alpha = ALPHA_PROT;
    options->special = SPECIAL_PROT;
    options->alpha_rc = NULL;
    options->norc = true;
  } else {
    options->alen = ALEN_DNA;
    options->alpha = ALPHA_DNA;
    options->special = SPECIAL_DNA;
    options->alpha_rc = ALPHA_RC_DNA;
  }
}

// predeclare routines so they can reference each-other.
static size_t routine_seq_data(FMKV_OPTIONS_T*, FMKV_STATS_T*, FMKV_STATE_T*, char*, size_t);
static size_t routine_seq_name(FMKV_OPTIONS_T*, FMKV_STATS_T*, FMKV_STATE_T*, char*, size_t);
static size_t routine_find_start(FMKV_OPTIONS_T*, FMKV_STATS_T*, FMKV_STATE_T*, char*, size_t);

// routine to read sequence data
static size_t routine_seq_data(FMKV_OPTIONS_T *opts, FMKV_STATS_T *stats,
    FMKV_STATE_T *state, char *buffer, size_t len) {
  size_t i, j, k, chain;
  int pos, order_plus;
  order_plus = opts->order + 1;
  if (state->nl) {
    state->nl = false;
    if (buffer[0] == '>') {
      state->routine = routine_seq_name;
      if (state->slen < stats->slen_min) stats->slen_min = state->slen;
      if (state->slen > stats->slen_max) stats->slen_max = state->slen;
      stats->total_slen += state->slen;
      return 1;
    }
  }
  for (i = 0; i < len; i++) {
    // check that byte is ASCII before using the hasher
    switch ((pos = (buffer[i] & 0x80 ? -1 : state->hasher[buffer[i] - '\0']))) {
      case BAD: // illegal but just set flag and treat as a specal character
        state->bad = true;
        // fall through
      case SPECIAL: // special character
        // chain interrupted -> erase history
        // oldest + 1 == newest, if newest is unset then no history to erase
        if (state->history[(state->oldest + 1) % order_plus]) {
          for (j = 0; j < order_plus; j++) {
            state->history[j] = NULL;
          }
          state->oldest = opts->order;
        }
        state->slen++;
        break;
      case NEWLINE: // newline character
        if ((i + 1) < len) {
          // don't bother using the flag as we can look ahead
          if (buffer[i+1] == '>') {
            state->nl = false;
            state->routine = routine_seq_name;
            if (state->slen < stats->slen_min) stats->slen_min = state->slen;
            if (state->slen > stats->slen_max) stats->slen_max = state->slen;
            stats->total_slen += state->slen;
            return i + 2;
          }
        } else { // last character in buffer so we need to use the flag
          state->nl = true;
        }
        // fall through
      case WHITESPACE: // whitespace charater
        break;
      default:
        // process the alphabet character
        ( state->history[state->oldest] = stats->letters+pos )->count++;
        stats->totals[0]++;
        chain = 1;
        for (j = state->oldest + 1; j < order_plus; j++, chain++) {
          if (state->history[j] == NULL) goto done_extend_chain;
          if (state->history[j]->letters == NULL) {
            if ((state->history[j]->letters = malloc(sizeof(FMKV_COUNT_T) * opts->alen)) == NULL) {
              fprintf(stderr, "Failed to allocate memory for letter counts"
                  " at chain depth %d: ", chain);
              perror(NULL);
              exit(EXIT_FAILURE);
            }
            for (k = 0; k < opts->alen; k++) {
              state->history[j]->letters[k].count = 0;
              state->history[j]->letters[k].letters = NULL;
            }
          }
          ( state->history[j] = state->history[j]->letters+pos )->count++;
          stats->totals[chain]++;
        }
        for (j = 0; j < state->oldest; j++, chain++) {
          if (state->history[j] == NULL) goto done_extend_chain;
          if (state->history[j]->letters == NULL) {
            if ((state->history[j]->letters = malloc(sizeof(FMKV_COUNT_T) * opts->alen)) == NULL) {
              fprintf(stderr, "Failed to allocate memory for letter counts"
                  " at chain depth %d: ", chain);
              perror(NULL);
              exit(EXIT_FAILURE);
            }
            for (k = 0; k < opts->alen; k++) {
              state->history[j]->letters[k].count = 0;
              state->history[j]->letters[k].letters = NULL;
            }
          }
          ( state->history[j] = state->history[j]->letters+pos )->count++;
          stats->totals[chain]++;
        }
done_extend_chain:
        state->oldest = state->oldest - 1;
        if (state->oldest < 0) state->oldest = opts->order;
        state->slen++;
        break;
    }
  }
  return len;
}

// routine to skip over the name/description line of the sequence
static size_t routine_seq_name(FMKV_OPTIONS_T *opts, FMKV_STATS_T *stats,
    FMKV_STATE_T *state, char *buffer, size_t len) {
  size_t i;
  for (i = 0; i < len; i++) {
    if (buffer[i] == '\n' || buffer[i] == '\r') {
      state->nl = true;
      state->routine = routine_seq_data;
      state->slen = 0;
      stats->total_seqs++;
      return i + 1;
    }
  }
  return len;
}

// routine to find the first sequence
static size_t routine_find_start(FMKV_OPTIONS_T *opts, FMKV_STATS_T *stats,
    FMKV_STATE_T *state, char *buffer, size_t len) {
  size_t i;
  for (i = 0; i < len;) {
    if (state->nl && buffer[i] == '>') {
      state->routine = routine_seq_name;
      state->nl = false;
      return i + 1;
    } else {
      state->nl = false;
      for (; i < len; i++) {
        if (buffer[i] == '\n' || buffer[i] == '\r') {
          state->nl = true;
          i++;
          break;
        }
      }
    }
  }
  return len;
}

// assume inputs are ASCII 7-bit in 8 bit bytes.
static void setup_hasher(int8_t *hasher, int alen, char **alpha, char *special) {
  int i;
  char *c;
  // set everything to illegal by default
  for (i = 0; i < 128; i++) {
    hasher[i] = BAD;
  }
  // add special
  for (c = special; *c != '\0'; c++) {
    hasher[*c -'\0'] = SPECIAL;
  }
  // add newlines
  hasher['\r'] = NEWLINE;
  hasher['\n'] = NEWLINE;
  // add whitespace
  hasher[' '] = WHITESPACE;
  hasher['\t'] = WHITESPACE;
  hasher['\v'] = WHITESPACE; //vertical tab, rather unlikely

  // add alphabet
  for (i = 0; i < alen; i++) {
    for (c = alpha[i]; *c != '\0'; c++) {
      hasher[*c - '\0'] = i;
    }
  }
}

static void process_fasta2(FMKV_OPTIONS_T *opts, FMKV_STATS_T *stats, FILE *fasta_fh, char *buffer, size_t buffer_len) {
  size_t bytes_read, offset, consumed, i;
  FMKV_STATE_T state;
  size_t (*prev_routine)(FMKV_OPTIONS_T*, FMKV_STATS_T*, FMKV_STATE_T*, char*, size_t);
  // init state
  state.nl = true;
  state.bad = false;
  state.routine = routine_find_start;
  setup_hasher(state.hasher, opts->alen, opts->alpha, opts->special);
  state.history = malloc(sizeof(FMKV_COUNT_T*) * (opts->order + 1));
  for (i = 0; i < (opts->order + 1); i++) state.history[i] = NULL;
  state.oldest = opts->order;
  //load data into buffer
  while ((bytes_read = fread(buffer, sizeof(char), buffer_len, fasta_fh)) > 0) {
    offset = 0;
    while (offset < bytes_read) {
      prev_routine = state.routine;
      consumed = state.routine(opts, stats, &state, buffer+offset, bytes_read - offset);
      if (consumed == 0 && state.routine == prev_routine) {
        fprintf(stderr, "Infinite loop detected!\n");
        abort(); // we'd want to debug this so an abort makes more sense than exit.
      }
      offset += consumed;
    }
  }
  free(state.history);
}

static void process_fasta(FMKV_OPTIONS_T *opts, FMKV_STATS_T *stats) {
  FILE *fasta_fh;
  size_t buffer_len, i;
  char *buffer;
  // get file handle
  if (strcmp(opts->fasta, "-") == 0) {
    // read from stdin
    fasta_fh = stdin;
  } else {
    // open file
    fasta_fh = fopen(opts->fasta, "r");
    // check it worked
    if (fasta_fh == NULL) {
      // report error and exit
      fprintf(stderr, "Failed to open fasta file \"%s\": ", opts->fasta);
      perror(NULL);
      exit(EXIT_FAILURE);
    }
  }
  // allocate 1MB buffer
  buffer_len =  (1 << 20);
  if ((buffer = malloc(sizeof(char) * buffer_len)) == NULL) {
    perror("Memory allocation for 1MB buffer failed");
    exit(EXIT_FAILURE);
  }
  // init stats
  stats->total_seqs = 0;
  stats->total_slen = 0;
  stats->slen_min = 0x7FFFFFFFFFFFFFFF;
  stats->slen_max = 0;
  if ((stats->letters = malloc(sizeof(FMKV_COUNT_T) * opts->alen)) == NULL) {
    perror("Memory allocation for top-level letter counts failed");
    exit(EXIT_FAILURE);
  }
  for (i = 0; i < opts->alen; i++) {
    stats->letters[i].count = 0;
    stats->letters[i].letters = NULL;
  }
  stats->totals = malloc(sizeof(int64_t) * (opts->order + 1));
  for (i = 0; i < (opts->order + 1); i++) stats->totals[i] = 0;
  // read and process sequences
  process_fasta2(opts, stats, fasta_fh, buffer, buffer_len);
  // clean up
  free(buffer);
  if (strcmp(opts->fasta, "-") != 0) {
    fclose(fasta_fh);
  }
}

static int64_t get_chain_count(FMKV_COUNT_T *counts, int order, int8_t *chain) {
  FMKV_COUNT_T *curr;
  int j;
  curr = counts+(chain[0]);
  for (j = 1; j <= order; j++) {
    if (curr->letters == NULL) return 0;
    curr = curr->letters+(chain[j]);
  }
  return curr->count;
}

static void rc_chain(int8_t *alpha_rc, int8_t *chain, int8_t *chain_rc, int order) {
  int i, j;
  for (i = 0, j = order; i < j; i++, j--) {
    chain_rc[i] = alpha_rc[chain[j]];
    chain_rc[j] = alpha_rc[chain[i]];
  }
  if (i == j) {
    chain_rc[i] = alpha_rc[chain[i]];
  }
}

static void output_chains(FMKV_COUNT_T *counts, int64_t total_counts, 
    long double pseudo, long double pseudo_frac,
    int alen, char **alpha, int8_t *alpha_rc, bool do_rc,
    int order, int8_t *chain, int8_t *chain_rc_buf, char *tuple, int len) {
  int i;
  int64_t count, count_rc;
  long double prob;
  for (i = 0; i < alen; i++) {
    tuple[len] = alpha[i][0];
    chain[len] = i;
    if (len == order) {
      tuple[len+1] = '\0';
      // calculate probability
      count = get_chain_count(counts, order, chain);
      if (do_rc) {
        rc_chain(alpha_rc, chain, chain_rc_buf, order);
        count_rc = get_chain_count(counts, order, chain_rc_buf);
        prob = (pseudo_frac + count + count_rc) / (pseudo + (2 * total_counts));
      } else {
        prob = (pseudo_frac + count) / (pseudo + total_counts);
      }
      printf("%s %9.3Le\n", tuple, prob);
    } else {
      output_chains(counts, total_counts, pseudo, pseudo_frac,
          alen, alpha, alpha_rc, do_rc,
          order, chain, chain_rc_buf, tuple, len + 1);
    }
  }
}

static void output_stats(FMKV_OPTIONS_T *opts, FMKV_STATS_T *stats) {
  int level;
  int8_t *chain, *chain_rc_buf, total_chains;
  long double pseudo_frac;
  char *buffer;

  fprintf(stdout, "# Count: %" PRId64 " Min: %" PRId64 " Max: %" PRId64 
      " Avg: %" PRId64 " Total: %" PRId64"\n", stats->total_seqs,
      stats->slen_min, stats->slen_max, stats->total_slen / stats->total_seqs,
      stats->total_slen);

  if ((chain = malloc(sizeof(int8_t) * (opts->order + 1))) == NULL) {
    perror("Memory allocation for chain failed");
    exit(EXIT_FAILURE);
  }
  if ((chain_rc_buf = malloc(sizeof(int8_t) * (opts->order + 1))) == NULL) {
    perror("Memory allocation for chain rc buffer failed");
    exit(EXIT_FAILURE);
  }

  if ((buffer = malloc(sizeof(char) * (opts->order + 2))) == NULL) {
    perror("Memory allocation for buffer failed");
    exit(EXIT_FAILURE);
  }

  total_chains = opts->alen;
  for (level = 0; level <= opts->order; level++) {
    fprintf(stdout, "# order %d\n", level);
    pseudo_frac = opts->pseudo / total_chains;
    output_chains(stats->letters, stats->totals[level],
        opts->pseudo, pseudo_frac,
        opts->alen, opts->alpha, opts->alpha_rc, !opts->norc, level,
        chain, chain_rc_buf, buffer, 0);
    total_chains *= opts->alen;
  }

  free(buffer);
  free(chain_rc_buf);
  free(chain);
}

int main(int argc, char **argv) {
  FMKV_OPTIONS_T opts;
  FMKV_STATS_T stats;

  process_arguments(&opts, argc, argv);
  process_fasta(&opts, &stats);
  output_stats(&opts, &stats);
  
  cleanup_stats(&opts, &stats);
  cleanup_options(&opts);
  return EXIT_SUCCESS;
}

/**********************************************************************/
/*
	MEME background models
*/
/**********************************************************************/

#ifndef BACKGROUND_H
#define BACKGROUND_H

#include "alphabet.h"
#include "hash_alph.h"

/* maximum size of background model */
// 475254 is required for a third-order protein model
#define MAX_BACK_SIZE  475254

/* compute the log probability of a substring of a sequence given the log
   cumulative probability in lcb:
   log Pr(S_{i,...,i+w-1} | H_0) 
*/
#define Log_back(lcb, i, w) (lcb[(i)+w] - lcb[i])

extern double *read_markov_model(
  char *pfile,					/* name of probability file */
  double *freq,					/* letter frequencies */
  char *alpha,					/* alphabet expected */
  bool add_x,				/* add x-tuples if true */
  bool rc,					/* average reverse complements*/
  int *order					/* order of model read */
);

extern char *i2s(
  int index
);

extern int s2i(
  char *string                                  /* the string to index */
);

extern int p2i(
  char *string,                                 /* the string to index */
  int w                                         // length of prefix
);

extern double *get_markov_from_sequence(
  char *seq,                    // the raw ASCII sequence (call may modify)
  const char *alpha,            // alphabet expected; should contain "X"
  bool rc,                   // average reverse complements if true 
  int order,                    // order of Markov model to create
  double pseudocount            // the pseudocount
);

extern double log_cum_back(
  char *seq,					/* the sequence */
  double *a_cp,					/* the conditional probs */
  int order,					/* the order of the model */
  double *logcumback				/* the result */
);

/*
 * Get log of the probability of each position in a sequence given a 
 * Markov background model.
 *
 * Note that the Markov model must be normalized for each prefix.
 * 
 * Returns the cumulative background as an array:
 *    logcumback_i = 0, i=0
 *        = log Pr(s_{0,i-1} | H_0), otherwise.
 * and the total (log) cumulative background probability.
 * 
 * The probability of any length-w substring starting at position i in the
 * sequence (in the context of the string) can then be computed as:
 *    last_p = i+w-1;
 *    log_p = logcumback[last_p+1] - logcumback[i];
 * 
 * The background model, H_0, is a Markov model defined by the
 * order, n, and the conditional probabilities, a_cp, where
 *    a_cp[s2i(wa)] = Pr(a | w).
 */
double calculate_log_cumulative_background(ALPH_T *alph, bool wildcard_only,
    int order, ARRAY_T *a_cp, const char *seq, double *logcumback);

#endif


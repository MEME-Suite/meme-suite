/* $Id: sequence_model.c,v 1.9 2006/02/06 08:33:15 tbailey Exp $
   $Log: sequence_model.c,v $
   Revision 1.9  2006/02/06 08:33:15  tbailey
   *** empty log message ***

   Revision 1.8  2006/02/06 07:57:42  tbailey
   Changed gradient routines to use mu not Nmu etc.

   Revision 1.7  2006/02/06 06:49:33  tbailey
   Merged zoops and oops sequence models.
*/

//
// SEQUENCE MODEL object functions
//
#include "sequence_model.h"

#define DEBUG 0

// Local globals

//
// Local functions
//

double oops_zoops_logit_y(
  MOTIF *motif,                 // the motif
  SEQUENCE *sequence,           // sequence struct
  double log_mu,		// \log(\mu)
  double log_mu_bar,		// \log(\bar{\mu})
  double *log_logit_y,          // \log \logit(y) (output)
  double *log_1_minus_logit_y   // \log (1-\logit(y)) (output)
);

void get_log_mu(
  MOTIF *motif,                 // the motif
  SEQUENCE *sequence,           // sequence struct
  BOOLEAN get_dmu,		// compute dmu / d W_{ai}, too
  double **mu_ai,		// \mu_{a,i} (output)
  double **mu_ai_bar,		// \overline{\mu_{a,i}}
  double *log_mu,		// \log(\mu)
  double *log_mu_bar		// \log(\bar{\mu})
);

void oops_zoops_grad_f (
  MOTIF *motif,			// the motif
  int c,                        // class of sequence
  double log_logit_y,           // \log(\logit(y))
  double log_1_minus_logit_y,   // \log(1-\logit(y))
  double log_mu,		// \log(\mu) 
  double log_mu_bar,           // \log(\overline{\mu})
  double **mu_ai,		// \mu_{a,i}
  double **mu_ai_bar,		// \overline{\mu_{a,i}}
  double *df                    // gradient of X w/r W
);


//
// Functions
//

//
// get_f_and_gradient
//
// Computes the objective function and gradient using
// the appropriate sequence model.
//
// Returns: -F(D), -df(D) (if requested)
//
// Side effects:
//   sets motif->f and  motif->oops_score
//   sets oops_site and oops_score for each sequence struct in db
//
double get_f_and_gradient(
  DATASET *db,                          // sequence dataset
  MOTIF *motif,                         // motif model (\theta_M)
  BOOLEAN get_gradient,                 // compute gradient if TRUE
  double *df                            // gradient of -F(D)
)
{
  double f_d = 0;
  f_d = oops_zoops(db, motif, get_gradient, df);
  if (motif->mtype == Zoops) {	// ZOOPS model
    fprintf(stdout, "motif->beta %f\n", motif->beta);
  } else if (motif->mtype == Noisy_oops){ 
    fprintf(stdout, "motif->q %f\n", motif->q); 
  }

  return (f_d);
} // get_f_and_gradient

//
// oops_zoops
//
// Compute the value of 
//   F() = \sum_{<X,C> \in D)} \log Pr(C | X, \theta)
// and its gradient for the OOPS or ZOOPS sequence model of X. 
// D is the dataset of labeled sequences, 
// \theta = <\theta_M, \theta_B> are the parameters of the motif 
// and background models, respectively.
//
// Returns -F(D) and -df(D) (if requested).
//
// Side effects: 
//      sets motif->f and motif->oops_score
//      sets oops_site, oops_score of each sequence in db
//

double oops_zoops(
  DATASET *db,                          // sequence dataset
  MOTIF *motif,                         // motif model (\theta_M)
  BOOLEAN get_gradient,                 // compute gradient if TRUE
  double *df                            // gradient of -F(D)
)
{
  int i;
  int nseqs = db->nseqs;                // number of sequences in dataset
  int nrows = motif->nrows;             // number of rows in PSSM (=A+1)
  int ncols = motif->ncols;             // number of columns in PSSM
  BOOLEAN revcomp = motif->revcomp;	// sites on both strands if true
  double logity;                        // \logit(y)
  double **mu_ai = NULL; 		// \mu_{a,i}
  double **mu_ai_bar = NULL;		// \overline{\mu_{a,i}}
  double log_logit_y;                   // \log \logit(y)
  double log_1_minus_logit_y;           // \log (1 - \logit(y))
  double log_mu, log_mu_bar;

  // Create a matrix to contain the sum of scores for each (position, base)
  // combination use in calculating gradient.
  if (get_gradient) {
    create_2array(mu_ai, double, nrows, ncols);
    if (revcomp) { create_2array(mu_ai_bar, double, nrows, ncols); }
    // initialize df vector to 0
    for (i=0; i<1+nrows*ncols; i++) df[i] = 0;		// W_{ai}
    if (motif->mtype == Zoops) df[i] = 0;		// W_{\beta}
  } // get_gradient

  //
  // Add contribution of each sequence to f()
  //
  motif->f = 0; 		// F(D), \sum_D log(Pr(C | X, \theta)
  motif->oops_score = 0.0;	// \sum_{C=+} oops_score(X) - 
                                //   \sum_{C=-} oops_score(X)
  for (i=0; i<nseqs; i++) {
    SEQUENCE *s = db->seqs[i];  // current sequence struct
    int class = s->class;

    //
    // compute logit(Pr(X,C=1 | theta) / Pr(X,C=0 | theta))
    //

    // get log_mu (and mu_ai if get_gradient) for current sequence
    get_log_mu(motif, s, get_gradient, mu_ai, mu_ai_bar, &log_mu, &log_mu_bar);

    // get logit(y) for current sequence
    logity = oops_zoops_logit_y(motif, s, log_mu, log_mu_bar, &log_logit_y, 
      &log_1_minus_logit_y);

    // Add F(<X,C>) to F(D)
    if (motif->mtype == Noisy_oops){
      motif->f += s->seq_score = (class == 0) ? LOG(1-motif->q) + LOG(1-logity) :
        LOG(logity + motif->q*(1 - logity));
    } else {
      motif->f += s->seq_score = (class == 0) ? log_1_minus_logit_y : log_logit_y;
    }

    // update OOPS score of motif
    motif->oops_score += (class == 1) ? s->oops_score : -s->oops_score;

    // add the contribution to the gradient from current sequence
    if (get_gradient) {
      oops_zoops_grad_f(motif, class, log_logit_y, log_1_minus_logit_y, 
        log_mu, log_mu_bar, mu_ai, mu_ai_bar, df);
      if (DEBUG) {
        for (i=1; i<ncols*nrows + 1; i++) {
          printf("oops_zoops: df[%d] %g\n", i, df[i]);
        }
        printf("oops_zoops: W_beta = %g\n", df[i]);
      }
    } // get_gradient

  } // sequence

  // Free memory.
  if (get_gradient) free_2array(mu_ai, nrows);
  return -(motif->f);                   // -F
} // oops_zoops

// 
// print_model_accuracy
//
// Side effects: 
//
void print_model_accuracy(
  MOTIF *motif,				// preallocated motif
  DATASET *db,				// pointer to dataset of sequences
  DATASET *test_db,			// test_db (NULL if none)
  int spos 				// known site position (< 0 if none)
)
{
  int i;
  char *seed = NULL;
  double train_pc = (spos > 0) ? 
    get_model_performance_coefficient(motif, db, spos) : 0;
  double test_acc = test_db ? 
    get_model_test_accuracy(motif, test_db, FALSE, FALSE) : 0;
  double test_pc = (test_db && spos > 0) ? 
    get_model_performance_coefficient(motif, test_db, spos) : 0;
  (void) get_f_and_gradient(db, motif, FALSE, NULL);// reset F() for training DB

  // get seed used in CG
  Resize(seed, motif->ncols, char);			// to hold seed
  for (i=0; i<motif->ncols; i++) seed[i] = unhash(motif->e_seed[i]);
  seed[i] = '\0';

  // print F(), F0() and accuracy measures for current start
  // F0() is F() of starting point (before 1st iteration of CG)
  printf("%s_start: Seq %d pos %d  d %d %s F() %8.3f  F0() %8.3f Train_PC %8.3f  Test_ACC %8.3f  Test_PC %8.3f\n",
    "   simple", motif->sps, motif->spc, 
    motif->branch, seed, motif->f, motif->f0, train_pc, test_acc, test_pc);
  fflush(stdout);

  myfree(seed);

} // print_model_accuracy

//
// oops_zoops_logit_y
/*
  Calculates logit(y) = 1/(1+e^{-y}) for a single (X, C) given a threshold
  V and a PSSM, where y = log(Pr(X,C=1|\theta) / Pr(X,C=0|\theta)).

  Assumes that log_mu and log_mu_bar are already computed.

  Returns logit(y).
  Also returns log(logit(y)) and log(1 - logit(y)).

*/
//
double oops_zoops_logit_y(
  MOTIF *motif,                 // the motif
  SEQUENCE *sequence,           // sequence struct
  double log_mu,                // \log(\mu)
  double log_mu_bar,            // log(\bar{\mu})
  double *log_logit_y,          // \log \logit(y) (output)
  double *log_1_minus_logit_y   // \log (1-\logit(y)) (output)
)
{
  double v = motif->v;          // prior ratio
  double beta = motif->beta;	// prob. of site in positive sequence
  //double beta;
  double y;			// y = log(Pr(X,C=1|theta) / Pr(X,C=0|theta))
  double logity;                // \logit(y)

  // FIXME
  // Note: beta is being optimised in the zoops model whereas beta
  //       is fixed to 1.0 for the Noisy_oops model (while optimising
  //       q). This allows the Noisy_oops model to use the same code
  //       as the OOPS and ZOOPS models - y for the Noisy_oops model
  //       is equal to y for the oops model (ie ZOOPS with beta = 1). 
  //       Once q has been optimised the final value of beta is 
  //       calculated and printed in the output.
  //if (motif->mtype == Noisy_oops) {
  //  beta = 1.0;
  //} else {
  //  beta = motif->beta;
  //}

  // calculate y
  if (motif->revcomp){
    // y = LOG(v * (\beta (\mu + \bar{\mu}) + 2 - (2*\beta))/2)
    double mu_plus_mu_bar = DELOG(LOG_SUM(log_mu, log_mu_bar));
    y = LOG(v * ((beta * mu_plus_mu_bar) + 2 - (2 * beta)) / 2);
  } else {
    // y = LOG(v * ((\beta \mu) + 1 - \beta));
    double mu = DELOG(log_mu);
    y = LOG(v * ((beta*mu) + 1 - beta)); 
  }

  // logit(y)
  logity = 1.0/(1+DELOG(-y));

  //
  // compute log(logit(y)) and log(1-logit(y))
  // note: log(1+exp(-x)) ~= exp(-x) when x > 3; this prevents overflow
  //
  *log_logit_y = (y > 3) ? -exp(-y) : log(logity);
  // note: log(1-x) ~= -x when x < 1e-3; this saves a call to LOG
  *log_1_minus_logit_y = (logity < 1e-3) ? -logity : LOG(1 - logity);

  return (logity);
} // oops_zoops_logit_y

//
// get_log_mu
//
// Calculates \log(\mu) and \log{\bar{\mu}} for given sequence and motif.
//
// Returns log_mu (and log_mu_bar), the log average odds of sites.
// If get_dmu is set, also returns mu_ai (and mu_ai_bar), the 
// partial derivatives of \mu with respect to W_ai.  Assumes
// that mu_ai, mu_ai_bar, log_mu and log_mu_bar are preallocated arrays.
//
// Also saves the maximum site score (oops_score) and offset (oops_site) for the
// sequence in the SEQUENCE struct.
//
void get_log_mu(
  MOTIF *motif,                 // the motif
  SEQUENCE *sequence,           // sequence struct
  BOOLEAN get_dmu,		// compute d \mu / d W_{ai}, too
  double **mu_ai,		// \log(\mu_{a,i}) (output)
  double **mu_ai_bar,          // \log(\overline{\mu_{a,i}})
  double *log_mu,		// \log(\mu)
  double *log_mu_bar		// \log(\bar{\mu})
)
{
  int i, j, k, a;
  double **pssm = motif->pssm;  // the motif
  double **o_psfm = motif->o_psfm;      // observed PSFM
  double **n_pscm = motif->n_pscm;      // normalized PSCM
  int nrows = motif->nrows;     // number of rows in motif
  int ncols = motif->ncols;     // width of motif
  double score, rev_score=0;    // log-odds score of a site
  double max_score = -HUGE_VAL; // score of OOPS site
  int *seq = sequence->seq;     // integer coded sequence
  int *rev_seq = sequence->rev_seq;     // reverse complement 
  int len = sequence->len;      // length of sequence
  int N = len - ncols + 1;      // number of possible sites
  double log_N = LOG(N);
  int rev_indx;			// index position of the reverse complement

  // Set mu_ai = 0
  if (get_dmu) {		// computing dmu/d W_{ai}
    for (a=0; a<nrows; a++) {
      for (i=0; i<ncols; i++) {
        mu_ai[a][i] = 0;
        if (motif->revcomp) mu_ai_bar[a][i] = 0;
      }
    }
  } // get_dmu

  // calculate the sum of the scores of all the possible sites
  // in the current sequence
  for (i=0; i<N; i++) {         // iterate over sites

    // compute log-odds score of site on the positive strand
    score = 0;
    rev_indx = len-ncols-i;  // index position of reverse complement site
    if (motif->revcomp) rev_score = 0;
    for (j=i, k=0 ; j<i+ncols; j++, k++) { // iterate over positions in site
      score += pssm[seq[j]][k]; // log-odds score of positive site
      // log-odds score of negative site
      if (motif->revcomp) rev_score += pssm[rev_seq[rev_indx+k]][k];  
    }

    *log_mu = i==0 ? score : LOG_SUM(*log_mu, score);
    if (motif->revcomp) *log_mu_bar = i==0 ? 
      rev_score : LOG_SUM(*log_mu_bar, rev_score);

    // compute mu_ai = 
    //  1/N (\sum_j=1^n (exp(s_j) N_{bi}/(N_{bi} + C_b) (\delta_{a=b} - f_{ai})
    // where b = X_{j}
    if (get_dmu) {
      // for positive site
      for (j=i, k=0; j<i+ncols; j++, k++) {     // positions in site
        int b = seq[j];                         // letter at position j
        double scaled_lr = exp(score) * n_pscm[b][k];   // scaled like. ratio
        for (a=0; a<nrows; a++) {               // letter in alphabet
          mu_ai[a][k] += (scaled_lr/N) * ((a == b) ? 
            1 - o_psfm[a][k] : -o_psfm[a][k]);
        } // letter in alphabet
      } // position in site on positive strand

      // for reverse complement
      if (motif->revcomp) {
        for (j=rev_indx, k=0; j<rev_indx+ncols; j++, k++) {
          int b = rev_seq[j];
          double scaled_lr = exp(rev_score) * n_pscm[b][k]; // scaled like.ratio
          for (a=0; a<nrows; a++) {               // letter in alphabet
            mu_ai_bar[a][k] += (scaled_lr/N) * 
              ((a == b) ? 1 - o_psfm[a][k] : -o_psfm[a][k]);
          } // letter in alphabet
        } // position in site on negative strand
      } // revcomp
    } // get_dmu

    // save maximum score and site
    if (score > max_score) {  				// positive strand
      sequence->oops_site = i;
      sequence->oops_score = score;
      sequence->oops_strand = TRUE;
      max_score = score;
    }
    if (motif->revcomp && rev_score > max_score) {	// negative strand
      sequence->oops_site = i;
      sequence->oops_score = rev_score;
      sequence->oops_strand = FALSE;
      max_score = rev_score;
    }
  } // site

  // finish computation of average
  *log_mu = *log_mu - log_N;
  if (motif->revcomp) { *log_mu_bar = *log_mu_bar - log_N; }

} // get_log_mu

//
// oops_zoops_grad_f
//
/*
  Calculates partial derivatives for each point (X, c) with respect to 
  W_{a,i} using the ZOOPS model.

  Assumes that mu_ai matrix, logity, and mu have been pre-computed by 
  logit_y().
*/
// 
void oops_zoops_grad_f(
  MOTIF *motif,			// the motif
  int c,                        // class of sequence
  double log_logit_y,           // \log \logit(y)
  double log_1_minus_logit_y,   // \log (1-\logit(y))
  double log_mu,		// \log(\mu) 
  double log_mu_bar,		// \log(\overline{\mu})
  double **mu_ai,		// \mu_{a,i}
  double **mu_ai_bar,		// \overline{\mu_{a,i}}
  double *df                    // -gradient of X w/r W (I/O)
)
{
  int a, i, m;
  int nrows = motif->nrows;	// number of rows in PSSM
  int ncols = motif->ncols;	// number of columns in PSSM
  double beta = motif->beta;	// probability a pos. sequence contains a site
  //double beta;			// probability a pos. sequence contains a site
  double q = motif->q;		// prob. C=1 given the sequence does not contain a site
  BOOLEAN revcomp = motif->revcomp;	// sites on both strands if TRUE
  // FIXME:
  //if (motif->mtype == Noisy_oops){
    //beta = 1.0;
  //} else {
    //beta = motif->beta;
  //}

//fprintf(stderr, "beta in grad_f %f\n", beta);

  if (motif->mtype == Noisy_oops){
    //
    // compute -df/dW_{ai} for Noisy_oops model
    //
    for (a=0, m=1; a<nrows; a++) {		// letter
      for (i=0; i<ncols; i++) {			// position
	if (revcomp) {
          fprintf(stderr, "sequence_model.c need to implement gradient for revcomp\n");
	} else {
          double mu = DELOG(log_mu);
          double logity = DELOG(log_logit_y);
	  if (c==0) {
            df[m] += logity * mu_ai[a][i] / mu;
	  } else if (c==1) {
            double num = log_1_minus_logit_y + log_logit_y + LOG(1-q);
            double denom = logity + q*(1-logity);
            df[m] -= DELOG(num) * mu_ai[a][i] / (denom * mu);
	  }
	}
	m++;
      } // position
    } // letter
  } else {
    //
    // compute -df/dW_{ai} for OOPS or ZOOPS model
    //
    for (a=0, m=1; a<nrows; a++) {                // letter
      for (i=0; i<ncols; i++) {                   // position
	if (revcomp) {
	  double mu_plus_mu_bar = exp(LOG_SUM(log_mu, log_mu_bar));
	  double denom = beta * mu_plus_mu_bar + 2 - 2 * beta;
	  if (c==0) {
	    df[m] += exp(log_logit_y) * beta * (mu_ai[a][i] + mu_ai_bar[a][i]) /
	      denom;
	  } else if (c==1) {
	    df[m] -= exp(log_1_minus_logit_y) * beta *
	      (mu_ai[a][i] + mu_ai_bar[a][i]) / denom;
	  }
	} else {
	  double denom = beta * exp(log_mu) + 1 - beta;
	  if (c==0) {
	    df[m] += beta * exp(log_logit_y) * mu_ai[a][i] / denom;
	  } else if (c==1) {
	    df[m] -= beta * exp(log_1_minus_logit_y) * mu_ai[a][i] / denom;
	  }
	}
	m++;
      } // position
    } // letter
  } // OOPS or ZOOPS

  // 
  // compute -dF / dW_{\beta} for ZOOPS  model
  //
  if (motif->mtype == Zoops) {
    if (revcomp) {
      fprintf(stderr, 
	"sequence_model.c: need to implement d F /d beta for revcomp!\n");
      exit(1);
    } else {
      double mu = exp(log_mu);
      if (c==0) {
	df[m] += exp(log_logit_y) * (mu - 1) / (beta * mu + 1 - beta);
      } else {
	df[m] -= exp(log_1_minus_logit_y) * (mu - 1) / (beta * mu + 1 - beta);
      }
    }
  } else if (motif->mtype == Noisy_oops){
    //
    // compute -dF / dq for Noisy_oops model
    //
    if (revcomp){
      fprintf(stderr,
        "sequence_model.c: need to implement d F /d q for revcomp!\n");
      exit(1);
    } else {
      double logity = DELOG(log_logit_y);
      if (c==0) {
        df[m] += 1.0/(1-q);
      } else {
        df[m] -= (1-logity)/ (logity + q *(1-logity));
      }
    }

  }

} // oops_zoops_grad_f

//
// Compute the site-level performance coefficient assuming
// that the known sites are at position "spos" in each
// positive sequence.  Predictes sites are the "oops_site"
// in each sequence.
//
double get_model_performance_coefficient(
  MOTIF *motif,				// the motif
  DATASET *db,				// sequence database
  int spos 				// position of known sites in sequences
					// 1st pos is spos = 1
)
{
  int i;
  double k_intersect_p = 0;
  double k_union_p = 0;

  if (spos > 0) {
    spos -= 1;                          // 0 is 1st position
    //for (i=0; i<db->npos; i++) {
    for (i=0; i<db->n_occur; i++) {
      int site = db->seqs[i]->oops_site;
      int kp_intersect = MAX(0, motif->ncols - abs(spos-site));
      int kp_union = (2 * motif->ncols) - kp_intersect;
      k_intersect_p += kp_intersect;
      k_union_p += kp_union;
    } // positive sequence
    return(k_intersect_p/k_union_p);
  } else {
    return(0);
  }
} // get_model_performance_coefficient

//
// Compute the accuracy = (TP+TN)/(N+P) of the motif on a set of test sequences.
// Prints the individual sequence oops site scores and F(X) if
// requested.  Prints the TP, TN, FP and FN if requested.
// A sequence X is correctly classified if Pr(C | Motif, X) > 0.5.
// Returns (TP+TN)/(N+P).
//
double get_model_test_accuracy(
  MOTIF *motif,			// the motif
  DATASET *test_db,		// the set of test sequences
  BOOLEAN print_seq_results,	// Print seq name, length, class, etc.
  BOOLEAN print_counts		// print TP, TN, FP, FN
)
{
  int i;
  int tp, fp, tn, fn;
  tp = fp = tn = fn = 0;

  // get the test sequence scores: Pr(C | X, theta)
  (void) get_f_and_gradient(test_db, motif, FALSE, NULL);
  for (i=0; i<test_db->nseqs; i++) {
    SEQUENCE *seq = test_db->seqs[i];
    if (seq->class == 0) {            // negative sequence
      if (exp(seq->seq_score) < 0.5) { fp++; } else { tn++; }
    } else {                          // positive sequence
      if (exp(seq->seq_score) < 0.5) { fn++; } else { tp++; }
    }
    if (print_seq_results) {
      printf("# %-20s\t%3d\t%2d\t%6d\t%*.*s\t%10.2f\t%8.3f\n",
	seq->name, seq->len, seq->class, seq->oops_site+1, 
	motif->ncols, motif->ncols, seq->ascii+seq->oops_site, seq->oops_score,
	exp(seq->seq_score));
    }
  }
  if (print_counts)
    printf("\n# Test accuracy: tp= %d tn= %d fp= %d fn= %d\n", tp, tn, fp, fn);

  return((tp+tn+0.0)/test_db->nseqs);
} // get_model_test_accuracy

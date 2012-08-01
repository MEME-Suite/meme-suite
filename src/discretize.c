/***********************************************************************
*								       *
*	MEME++							       *
*	Copyright 2000-2012, The Regents of the University of California    *
*	Author: Timothy L. Bailey				       *
*								       *
***********************************************************************/
#include "meme.h"
#include "dpalign.h"
#include "fisher_exact.h"
#include "calculate_p_y.h"
#include "logs.h"
#include "new_starts.h"
#include "ranksum_test.h"

/* rounding stuff */
#define RNDEPS 1e-12

static int ma_adjust(
  P_PROB sites,                                 /* the sites */
  int nsites,                                   /* the number of sites */
  int w,                                        /* width of sites */
  int flank,                                    /* add flank cols on left+rgt */
  int min_w,		 			/* minimum width allowed */
  DATASET *dataset,  				/* the dataset */
  int *off 					/* best offset */
);

/***********************************************************************/
/*
	get_best_nsites_llr

	Find the value of nsites that minimizes the significance of the
	log likelihood ratio.

	Returns nsites.
*/
/***********************************************************************/
static int get_best_nsites_llr (
  MODEL *model,					/* the model */
  DATASET *dataset,				/* the dataset */
  int min_nsites,				/* minimum sites */
  int max_nsites,				/* minimum sites */
  int w, 	 				/* width of motif */
  int n_maxima,					/* number of maxima */
  P_PROB maxima,				/* the maxima positions */
  double *col_scores,				/* column scores */
  double *best_log_ev				/* best E-value */
)
{
  int i;
  MOTYPE mtype = model->mtype;			/* type of model */
  int n_nsites; 				/* number of different nsites */
  int nsites;					/* optimal number of sites */
  S_POINT *s_points = NULL;			/* for use with align_top...*/

  /* limit maximum nsites */
  max_nsites = MIN(n_maxima, max_nsites);	
  n_nsites = max_nsites-min_nsites+1;	

  /* create array for use by align_top_subsequences */
  Resize(s_points, n_nsites, S_POINT);

  /* initialize the s_points */
  for (i=0, nsites=min_nsites; i<n_nsites; i++, nsites++) {
    s_points[i].nsites0 = nsites;		/* number of sites */
    s_points[i].score = LITTLE;			/* no score yet */
    s_points[i].evaluate = TRUE;                /* Evaluate at every s_point */
  }

  // Renormalize the prior.
  get_not_o(dataset, model->w);
  // TLB: Works better without the following line on Yeast examples.
  //add_psp_to_log_not_o(dataset, model->w, model->invcomp, model->mtype);

  /* 
     align the top nsites sorted subsequences and compute the objective 
     function on each alignment 
  */
  (void) align_top_subsequences(mtype, w, dataset, 0, 0, 0, 0, n_nsites, 
    n_maxima, maxima, col_scores, s_points);

  /* 
     determine the significance of the score for each number of 
     sites and chose the number of sites to minimize it 
  */
  *best_log_ev = BIG;
  nsites = 0;
  for (i=0; i<n_nsites; i++) {			/* nsites */
    double score = s_points[i].score;		/* -log_pop */
    int N = s_points[i].nsites0;
    double wN = s_points[i].wgt_nsites; 
    double log_ev = get_log_sig(score, model->mtype, w, wN, N, model->invcomp,
      model->pal, dataset);
    RND(log_ev, RNDDIG, log_ev);

    if (TRACE) printf("w %d N %d wN %f log_ev %f \n", w, N, wN, log_ev);

    /* save if best so far */
    if (RNDEPS < *best_log_ev - log_ev) {	/* best E-value */
      nsites = N;				/* number of sites */
      *best_log_ev = log_ev;
    }
  } /* nsites */

  myfree(s_points);

  return nsites;
} /* get_best_nsites_llr */


/***********************************************************************/
/*
	set_z

	Set the z to 1/0 using list of sites (maxima).
*/
/***********************************************************************/
void set_z (
  MODEL *model,					/* the model */
  DATASET *dataset 				/* the dataset */
)
{
  int i, j;
  int nsites = model->nsites_dis;		/* new nsites */
  P_PROB maxima = model->maxima;		/* the maxima positions */
  int n_samples = dataset->n_samples;		/* number of sequences */
  SAMPLE **samples = dataset->samples;		/* sequences */
  BOOLEAN invcomp = model->invcomp;

  /* set all z to 0 */
  for (i=0; i<n_samples; i++) {			/* sequence */
    SAMPLE *s = samples[i];			/* sample i */
    int lseq = s->length;			/* length of sequence */
    int min_j = invcomp ? -lseq : 0;		// minimum Z_i
    int max_j = lseq;				// maximum Z_i
    double *zi = s->z;				// zi[j], j in [-lseq...+lseq] 
    for (j=min_j; j<=max_j; j++) {		// Z_i = j
      Zi(j) = 0;
    }
  }

  /* set z 1 for selected sites */
  for (i=0; i<nsites; i++) {
    SAMPLE *s = samples[maxima[i].x];		/* sample */
    int y = maxima[i].y;			/* position of site */
    double *zi = s->z;				// zi[j], j in [-lseq...+lseq] 
    int j = maxima[i].ic ? -(y+1) : y+1;	// value of Z_i
    Zi(j) = 1.0;
  }

} /* set_z */

/***********************************************************************/
/*
	set_pY

	Initialize pY from z with given offset.
*/
/***********************************************************************/
void set_pY(
  int w, 				/* motif width */
  BOOLEAN invcomp, 			/* use reverse complement strand, too */
  BOOLEAN pal,				/* force palindrome */
  DATASET *dataset,			/* the dataset */
  int off				/* offset to shift motif */
)
{
  int i, j;
  int n_samples = dataset->n_samples;		/* number of sequences */
  SAMPLE **samples = dataset->samples;		/* sequences */

  /* 
    put integerized, weighted log z into pY array
  */
  for (i=0; i<n_samples; i++) {			/* sequence */
    SAMPLE *s = samples[i];			/* sequence i */
    int lseq = s->length;			/* sequence length */
    int last_j = lseq-w;			/* last start */
    double *zi = s->z;				// zi[j], j in [-lseq...+lseq] 
    double sw = s->sw;				/* weight of sequence */
    int *pY = s->pY[0];				/* p(Y_j | theta_1) both */
    char *pYic = s->pYic;			/* site on - strand */

    if (lseq < w) continue;			/* sequence too short */

    /* initialize pY and pYic */
    for (j=0; j<=last_j; j++) {
      pY[j] = INT_LOG(0.0);			/* z == 0 */
      pYic[j] = '\0';				/* site on + strand */
    }
    for (j=0; j<lseq; j++) {			/* site start */
      int jj = j + off;				/* new site start */
      int k = jj+1;				// Z_i = k

      if (jj<0 || jj>last_j) continue;

      /* no z available? */
      if (j > last_j) {				/* no z available */
        pY[jj] = 0;				/* no site */
        pYic[jj] = '\0';			/* strand doesn't matter */
        continue;
      } 

      /* not using inverse strand, too? */
      if (!invcomp) {
        pY[jj] = INT_LOG(sw * Zi(k));
        pYic[jj] = '\0';			/* site on + strand */
        continue;
      } 

      /* using inverse complement strand, too */
      if (pal) {				// use sum of Zi(-k)+Zi(k)
        pY[jj] = INT_LOG(sw * MIN(1.0,(Zi(-k)+Zi(k))));	// FIXME??
      } else if (Zi(-k) > Zi(k)) {		// - strand
        pY[jj] = INT_LOG(sw * Zi(-k));
      } else {					// + strand
        pY[jj] = INT_LOG(sw * Zi(k));
      }
      pYic[jj] = (Zi(-k) > Zi(k)) ? '\1' : '\0';	/* choose strand */

    } /* site start */

  } /* sequence */

} /* set_pY */


/**********************************************************************/
/*
	ma_adj

	Shorten a motif to the longest g-alignment of width at least
	min_w.  A g-alignment is an alignment with no more than g
	gapped sequences per column.  Values of g in [0..] are tried
	until an aligment of width min_w or greater is found.

	Returns best width and offset.
*/
/**********************************************************************/
static int ma_adjust(
  P_PROB sites,                                 /* the sites */
  int nsites,                                   /* the number of sites */ 
  int w,                                        /* width of sites */ 
  int flank,                                    /* add flank cols on left+rgt */
  int min_w,		 			/* minimum width allowed */
  DATASET *dataset,  				/* the dataset */
  int *off					/* best offset */
)
{
  char **ma;					/* multiple aligment */
  int left = MIN(flank, sites[0].y);		/* left edge after algnmnt. */
  int right = left+w-1;				/* right edge after algnmnt. */

  /* get the multiple alignment */
  ma = dp_multi_align(sites, nsites, w, flank, dataset);

  /* get longest g-alignment of width at least min_w */
  (void) g_align(ma, nsites, strlen(ma[0]), left, right, min_w, off, &w);

  /* free space */
  free_2array(ma, nsites);

  return w;					/* return the width */
} /* ma_adjust */


/***********************************************************************/
/*
	get_sites_for_model

	Get the sites with maximal 
		MEME Classic: 	z_ij 
		New MEME: 	computes probability of each site
	(according to model type) and store them in model->maxima.

	Returns the number of maxima.
*/
/***********************************************************************/
int get_sites_for_model(
  BOOLEAN sort,				// sort sites by z_ij if TRUE
  BOOLEAN positive,			// dataset is positive sequences if TRUE
  int max_w,				// maximum width of sites
  MODEL *model,				/* the model */
  DATASET *dataset			/* the dataset */
) {
  int i, j;

  BOOLEAN meme_classic = dataset->meme_classic;
  int w = model->w;
  BOOLEAN all_max = (dataset->objfun==LE);	// get ties for maxima

  // Create space in the model for storing the maxima.
  int n_maxima = (model->mtype==Tcm || all_max) ? ps(dataset, model->min_w) : dataset->n_samples;
  int old_n_maxima = positive ? 0 : model->nsites_dis;	// adding negative sites?
  Resize(model->maxima, n_maxima + old_n_maxima, p_prob);
  
  // Predict the sites.
  if (meme_classic) {
    // initialize pY from z 
    // FIXME---using z seems wrong since it means that sequences
    // with 2 sites will have sites with z=1/2, and those sites
    // will not sort to the top of the maxima list.
    set_pY(w, model->invcomp, model->pal, dataset, 0);
  } else { 
    /* Evaluate the matches of that motif in the dataset
     * (ie initialise p(Y_ij | theta)):
     */
    // Convert motif to integer format for get_pY.
    THETA logtheta = model->logtheta;
    int **ltheta;			// integer log theta
    create_2array(ltheta, int, MAXSITE, dataset->alength+1);
    for (i=0; i<w; i++) {
      for (j=0; j<dataset->alength; j++) {
        ltheta[i][j] = (int)(SCALE_LOGS * logtheta(i,j));
      }
      ltheta[i][j] = INT_LOG(1e-3);	// score for 'X'
    }
    // Set pY.
    if (model->invcomp) {
      get_pY(dataset, ltheta, w, 1);
      get_pY(dataset, ltheta, w, 2);
      combine_strands(dataset->samples, dataset->n_samples, w);
    } else {
      get_pY(dataset, ltheta, w, 0);
    }
    free_2array(ltheta, MAXSITE);
  } //

  // Don't include the PSP probabilities in log_not_o (used in 
  // get_max_py_times_not_o()) because z already takes them into account.
  get_not_o(dataset, w);

  // Offset list past positive sites so new sites will be added after.
  P_PROB maxima = model->maxima + old_n_maxima;		

  // Get the possible sites using maximum width.  
  n_maxima = get_max_pY_times_not_o(model->mtype, dataset, max_w, maxima, model->invcomp, FALSE, all_max);

  // Check that we found enough maxima.
  if (positive && n_maxima < model->min_nsites) return(n_maxima);

  // Store sites in model->maxima.
  for (i=0; i<n_maxima; i++) {
    int x = maxima[i].x;
    int y = maxima[i].y;
    SAMPLE *s = dataset->samples[x];
    double score = 0;

    if (meme_classic) {				// MEME CLASSIC
      double *zi = s->z;				// Zi[j], j in [-lseq...+lseq]
      int j = y + 1;					// Z_i = j
      double z = model->invcomp ? MIN(1.0,Zi(-j)+Zi(j)) : Zi(j);
      score = z; 

    } else {					// NEW MEME
      score = s->pY[0][y];
      //FIXME: is this needed?
      //maxima[i].ic = model->invcomp & s->pYic[y];
    }

    RND(score, 11, maxima[i].prob);
    maxima[i].positive = positive;
  }

  // Save the number of sites in nsites_dis.
  model->nsites_dis = n_maxima + old_n_maxima;

  // Sort all the sites if requested.
  if (sort) qsort((char *) model->maxima, model->nsites_dis, sizeof(p_prob), pY_compare);

#ifdef DEBUG
#ifdef PARALLEL
#undef printf
#endif
  printf("\n");
  for (i=0; positive && i<n_maxima + old_n_maxima; i++) {
    int x = model->maxima[i].x;
    int y = model->maxima[i].y;
    double prob = model->maxima[i].prob;
    BOOLEAN pos = model->maxima[i].positive;
    SAMPLE *s = dataset->samples[x];
    printf("max %d %15.2e x %d y %d pos? %d\n", i, prob, x, y, pos);
  }
  fflush(stdout);
#ifdef PARALLEL
#define printf if (mpMyID() == 0) printf
#endif
#endif

  return(n_maxima);
} // get_sites_for_model


/***********************************************************************/
/*
	discretize_llr	

	Search over width and offset of motif to minimize E-value of
	log likelihood ratio.  

		1) get best nsites using E-value
		2) calculate p-value of each column of motif
		3) shorten using p-value
		4) get best nsites using E-value

	Sets z to 1.0 for sites, 0 for non-sites in dataset.
	Sets w, nsites_dis, maxima and sig in model.

	Returns the optimum number of sites.
*/
/***********************************************************************/
static double discretize_llr(
  MODEL *model,				/* the model */
  DATASET *dataset			/* the dataset */
)
{
  int i;
  int w, best_w, min_w, max_w, ini_w, ma_w;	/* motif width */
  double log_pop;				/* log product of p-values */
  double log_pv, best_log_pv;			/* log p-value of motif */
  double log_ev, best_log_ev;			/* log E-value of score */
  int ma_off=0;					/* multiple alignment offset */
  int best_off;					/* motif offset */
  int nsites=0, best_nsites=0;			/* number of sites */
  double col_scores[MAXSITE];			/* column scores */
  int min_nsites = model->min_nsites;		/* minimum nsites */
  int max_nsites = model->max_nsites;		/* maximum nsites */

  /* 
    set minimum and maximum widths
  */
  ini_w = best_w = model->w;			/* initial motif width */
  min_w = model->min_w;				/* minimum width */
  max_w = ini_w;				/* maximum width */
  w = 0;

  // Put the possible sites, sorted, into the model.
  int n_maxima = get_sites_for_model(TRUE, TRUE, max_w, model, dataset);
  if (n_maxima < min_nsites) return(nsites);

  /* 
    get the best number of sites using the full motif width
  */
  best_nsites = (min_nsites==max_nsites) ? min_nsites :
    get_best_nsites_llr(model, dataset, min_nsites, max_nsites,
     max_w, n_maxima, model->maxima, col_scores, &log_ev);
  if (best_nsites < min_nsites) return nsites;

  /* trim the alignment to include the minimum possible number of gaps */
  ma_w = ini_w;
  if (dataset->ma_adj) {
    int flank = w/2;				/* amt. of flank for mult. a. */
    ma_w = ma_adjust(model->maxima, best_nsites, max_w, flank, min_w, dataset, 
      &ma_off);
    max_w = ma_w;				/* new maximum width */
    /*
      update the maxima positions by shifting them
    */
    for (i=0; i<best_nsites; i++) {
      BOOLEAN ic = model->maxima[i].ic;			/* on - strand */
      model->maxima[i].y += (ic ? ini_w-ma_w-ma_off : ma_off);
    }
  } /* ma_adj */

  /* 
    get the p-values of the columns given the best number of sites
    and the gap-trimmed width
  */
  (void) get_best_nsites_llr(model, dataset, best_nsites, best_nsites,
    max_w, n_maxima, model->maxima, col_scores, &log_ev);

  /* 
    shorten the motif: find subsequence of columns with best p-value
  */
  best_log_pv = best_log_ev = BIG;
  best_off = 0;
  for (w=min_w; w<=max_w; w++) {		/* width */
    int l_off;					/* left offset */

    for (l_off=0; l_off<=max_w-w; l_off++) {	/* left edge */

      /* get the product of column p-values */
      for (i=log_pop=0; i<w; i++) log_pop += col_scores[i+l_off];

      /* get the p-value of the pop */
      log_pv =
        get_log_sig(-log_pop, model->mtype, w, best_nsites, 0, model->invcomp, model->pal, dataset);

      if (TRACE) 
        printf(
        "ini_w %d ma_w %d w %d ma_off %d off %d log_pv %f\n", ini_w, ma_w, w, ma_off, l_off, log_pv);

      /* save if best so far: better log_pv */
      if (RNDEPS < best_log_pv - log_pv) {
        if (TRACE) printf("better: w %d best log_pv %g\n", w, log_pv);
	best_w = w;
	best_off = l_off;
	best_log_pv = log_pv;
      }
    } /* l_off */
  } /* w  */

  /*
    update the maxima positions by shifting them
  */
  for (i=0; i<best_nsites; i++) {
    BOOLEAN ic = model->maxima[i].ic;			/* on - strand */
    model->maxima[i].y += (ic ? ma_w-best_w-best_off : best_off);
  }
  
  /* 
    get the best number of sites for the shortened motif and the final E-value 
  */
  best_nsites =
    get_best_nsites_llr(model, dataset, min_nsites, best_nsites,
     best_w, n_maxima, model->maxima, col_scores, &best_log_ev);

  /* 
    set the best motif info in the model and
    discretize the sites in z using the best width, offset and nsites 
  */
  model->w = best_w;				/* best width */
  model->nsites_dis = best_nsites;		/* after discretization */
  model->logpv = best_log_pv;			/* p-value */
  model->logev = best_log_ev;			/* E-value */
  set_z(model, dataset);

  if (TRACE) 
   printf( 
   "ini_w %d ma_w %d w %d ma_off %d off %d nsites %d pv %9.2e EV %9.2e\n",
    ini_w, ma_w, best_w, ma_off, best_off, best_nsites, exp(best_log_pv), exp(best_log_ev));

  return best_nsites; 
} /* discretize_llr */


/***********************************************************************/
/*
	round_model

	Round the model so that there are only n values of f_ai.
	This reduces the search space of models to FIXME:
*/
/***********************************************************************/
static void round_model(
  MODEL *model,			// the model
  DATASET *dataset,		// the dataset
  int n,			// round so only n possibilities for f_ai
  double pseudo 		// use add-pseudo count prior
 
) {

  int d = n - 1;		// divisor to get n values of f_ai
  THETA theta = model->theta;
  THETA logtheta = model->logtheta;
  int alen = dataset->alength;

  int i, j;
  for (i=0; i<model->w; i++) {
    double sum = 0;
    // Round the entries in theta and add pseudocount.
    for (j=0; j<alen-1; j++) {
      sum += theta(i,j) = NINT(d * theta(i,j));
    }
    theta(i,j) = MAX(0.0, d - sum);
    // Normalize theta.
    for (j=0; j<alen; j++) {
      theta(i,j) = (theta(i,j) + pseudo/alen) / (d + pseudo);
    }
  }
 
  // Convert theta to log form.
  convert_theta_to_log(model, dataset);

} // round_model

/***********************************************************************/
/*
	find_best_sequence_enrichment_threshold_rank_sum

	1) Put the site with highest probability in each sequence
	   in model->maxima[], sorted (computes sites de novo from model->logtheta).
	2) Copy the sorted positive sites to another array.
	3) Append the negative sites to model->maxima[] and sort them together.
	4) Find the probability threshold giving the best Rank Sum p-value.
	5) Restore the sorted positive sites to model->maxima.
*/
/***********************************************************************/
static void find_best_sequence_enrichment_threshold_rank_sum(
  MODEL *model,				/* the model */
  DATASET *pos_dataset,			/* the positive dataset */
  DATASET *neg_dataset			/* the negative dataset */
) {

  int i;

  // Put the positive sites into model->maxima (sorted because we need that
  // when we restore them).
  int n_pos = get_sites_for_model(TRUE, TRUE, model->w, model, pos_dataset);

  // Copy the sorted positive sequence maxima here so we can restore them later.
  P_PROB maxima = NULL;
  Resize(maxima, model->nsites_dis, p_prob);
  memcpy(maxima, model->maxima, model->nsites_dis * sizeof(p_prob));

  // Append the negative sites in model->maxima and sort ALL the sites by probability.
  int n_neg = get_sites_for_model(TRUE, FALSE, model->w, model, neg_dataset);

  //
  // Compute the number of positive and negative sites above each probability threshold
  // and compute the enrichment p-value.
  //
  double best_log_prob = 0;
  int n_tot = n_pos + n_neg;		// total sites
  P_PROB sites = model->maxima;		// positive and negative sites

//FIXME
// old way
  // Put the positive scores and negative scores in two sorted arrays.
// new way
  // Create arrays containing all minimal scores.
  double *pos_scores = NULL;
  Resize(pos_scores, n_pos, double);
  double *neg_scores = NULL;
  Resize(neg_scores, n_neg, double);
if (0){
  int ii = 0;
  int jj = 0;
  for (i=0; i<n_tot; i++) {
    if (sites[i].positive) {
      pos_scores[ii++] = sites[i].prob;
    } else {
      neg_scores[jj++] = sites[i].prob;
    }
  }
}
  // Set all scores to minimum.
  for (i=0; i<n_pos; i++) pos_scores[i] = -BIG;
  for (i=0; i<n_neg; i++) neg_scores[i] = -BIG;

  // Create arrays to hold cummulative number of positives and negatives.
  int *n_pos_over = calloc(n_tot, sizeof(int));	// number of positive sites >= threshold
  int *n_neg_over = calloc(n_tot, sizeof(int));	// number of negative sites >= threshold

  //
  // Compute Rank Sum Test p-value at each threshold.
  //
  model->logpv = 0;			// best log(p-value)
  int new_score_k = -1;
  BOOLEAN mixed_run_of_same_score = FALSE;
  int k = 0; 
  int n_pos_seen = 0;
  int n_neg_seen = 0;
  // Record first score.
  if (sites[0].positive) {
    n_pos_over[0]=1; 
    pos_scores[n_pos_seen++] = sites[0].prob;
  } else {
    n_neg_over[0]=1;
    neg_scores[n_neg_seen++] = sites[0].prob;
  }

  for (i=1; i<n_tot; i++, k++) {

    // Record the current score.
    if (sites[i].positive) { 
      pos_scores[n_pos_seen++] = sites[i].prob;
    } else {
      neg_scores[n_neg_seen++] = sites[i].prob;
    }

    // Record the counts for threshold just under the current site i.
    if (sites[i].positive) {
      n_pos_over[i] = n_pos_over[k] + 1; n_neg_over[i] = n_neg_over[k];
    } else {
      n_neg_over[i] = n_neg_over[k] + 1; n_pos_over[i] = n_pos_over[k];
    }

#ifdef DEBUG2
    int w = model->w;
    int x = sites[k].x;
    int y = sites[k].y;
    char *s = (sites[k].positive) ? pos_dataset->samples[x]->seq : neg_dataset->samples[x]->seq;
    fprintf(stderr, "k= %d type %d pos %d neg %d score %.2e seq_no %d offset %d %*.*s\n", k, sites[k].positive, n_pos_over[k], n_neg_over[k], sites[k].prob, x, y, w, w, s+y);
#endif

    // Continue down list where all the points are from the same dataset.
    // Keep track of last previous position in list with a different score
    // from the current score.
    if (!mixed_run_of_same_score && sites[i].positive == sites[k].positive) {
      if (sites[i].prob != sites[k].prob) new_score_k = k;
      // Don't skip if last score.
      if (i < n_tot-1) continue;
    }

    // Reached end of run of sites from same dataset.
    int i_threshold = 0;
    if (sites[i].prob != sites[k].prob) {
      // Current site has worse score so threshold is at previous site.
      i_threshold = k;
    } else if (new_score_k != -1) {
      // Current site has same core so threshold is at previous site with 
      // different score in the current run.
      i_threshold = new_score_k;
    } else {
      // Mixed run of same score. Continue down the list until any 
      // new score is found regardless of from which dataset.
      mixed_run_of_same_score = TRUE;
      continue;
    } // mixed run of same score

    // Reset for next run of same score.
    new_score_k = -1;
    mixed_run_of_same_score = FALSE;

//FIXME: this is the old way that ignores the scores under the threshold
    int t = i_threshold;
if(0){
    // Compute the Rank Sum Test p-value.
    if (n_neg_over[t] == 0 || n_pos_over[t] == 0) {
      continue;
    }
    RSR_T *rsr = ranksum_from_sets(pos_scores, n_pos_over[t], neg_scores, n_neg_over[t]);
    //double logpv = log(rsr->p_left);
}
    // Compute rank-sum test considering all scores under threshold
    // to be tied for last place.
    RSR_T *rsr = ranksum_from_sets(pos_scores, n_pos, neg_scores, n_neg);
    double logpv = rsr->log_p_left;
    myfree(rsr);
//fprintf(stderr, "t %d score %e logpv %e\n", t, sites[i_threshold].prob, logpv);

    // Save best logp and best number of positive sites.
    if (logpv < model->logpv) {
      model->logpv = logpv;			// Best p-value.
      model->nsites_dis = n_pos_over[t];	// Best number of positive sites.
      model->neg_nsites_dis = n_neg_over[t];	// Best number of negative sites.
      model->threshold = sites[t].prob;		// score threshold
    }
  } // main loop
#include "assert.h"
  assert(n_pos_seen == n_pos);
  assert(n_neg_seen == n_neg);

  // Put the positive sites back into model->maxima because will need them to set pY.
  // Make sure they are sorted so the best sites will be at top when we reset nsites_dis.
  myfree(model->maxima);
  model->maxima = maxima;

  // Free space.
  myfree(n_pos_over);
  myfree(n_neg_over);
  myfree(pos_scores);
  myfree(neg_scores);
  
} // find_best_sequence_enrichment_threshold_rank_sum

/***********************************************************************/
/*
	find_best_sequence_enrichment_threshold_fet

	1) Put the site with highest probability in each sequence
	   in model->maxima[], sorted (computes sites de novo from model->logtheta).
	2) Copy the sorted positive sites to another array.
	3) Append the negative sites to model->maxima[] and sort them together.
	4) Find the probability threshold giving the best Fisher Exact Test p-value.
	5) Restore the sorted positive sites to model->maxima.
*/
/***********************************************************************/
static void find_best_sequence_enrichment_threshold_fet(
  MODEL *model,				/* the model */
  DATASET *pos_dataset,			/* the positive dataset */
  DATASET *neg_dataset			/* the negative dataset */
) {

  // Put the positive sites into model->maxima (sorted because we need that
  // when we restore them).
  int n_pos = get_sites_for_model(TRUE, TRUE, model->w, model, pos_dataset);

  // Copy the sorted positive sequence maxima here so we can restore them later.
  P_PROB maxima = NULL;
  Resize(maxima, model->nsites_dis, p_prob);
  memcpy(maxima, model->maxima, model->nsites_dis * sizeof(p_prob));

  // Append the negative sites in model->maxima and sort ALL the sites by probability.
  int n_neg = get_sites_for_model(TRUE, FALSE, model->w, model, neg_dataset);

  //
  // Compute the number of positive and negative sites above each probability threshold
  // and compute the enrichment p-value.
  //
  double best_log_prob = 0;
  int n_tot = n_pos + n_neg;		// total sites
  P_PROB sites = model->maxima;		// positive and negative sites

  // Create arrays to hold cummulative number of positives and negatives.
  int *n_pos_over = calloc(n_tot, sizeof(int));	// number of positive sites >= threshold
  int *n_neg_over = calloc(n_tot, sizeof(int));	// number of negative sites >= threshold

  //
  // Compute Fisher Exact Test p-value at each threshold.
  //
  model->logpv = 0;			// best log(p-value)
  int new_score_k = -1;
  BOOLEAN mixed_run_of_same_score = FALSE;
  int k = 0; 
  if (sites[0].positive) n_pos_over[0]=1; else n_neg_over[0]=1;

  int i;
  for (i=1; i<n_tot; i++, k++) {

    // Record the counts for threshold just under the current site i.
    if (sites[i].positive) {
      n_pos_over[i] = n_pos_over[k] + 1; n_neg_over[i] = n_neg_over[k];
    } else {
      n_neg_over[i] = n_neg_over[k] + 1; n_pos_over[i] = n_pos_over[k];
    }

#ifdef DEBUG2
    int w = model->w;
    int x = sites[k].x;
    int y = sites[k].y;
    char *s = (sites[k].positive) ? pos_dataset->samples[x]->seq : neg_dataset->samples[x]->seq;
    printf("k= %d type %d pos %d neg %d score %.2e seq_no %d offset %d %*.*s\n", k, sites[k].positive, n_pos_over[k], n_neg_over[k], sites[k].prob, x, y, w, w, s+y);
#endif

    // Continue down list where all the points are from the same dataset.
    // Keep track of last previous position in list with a different score
    // from the current score.
    if (!mixed_run_of_same_score && sites[i].positive == sites[k].positive) {
      if (sites[i].prob != sites[k].prob) new_score_k = k;
      continue;
    }

    // Reached end of run of sites from same dataset.
    int i_threshold = 0;
    if (sites[i].prob != sites[k].prob) {
      // Current site has worse score so threshold is at previous site.
      i_threshold = k;
    } else if (new_score_k != -1) {
      // Current site has same core so threshold is at previous site with 
      // different score in the current run.
      i_threshold = new_score_k;
    } else {
      // Mixed run of same score. Continue down the list until any 
      // new score is found regardless of from which dataset.
      mixed_run_of_same_score = TRUE;
      continue;
    } // mixed run of same score

    // Reset for next run of same score.
    new_score_k = -1;
    mixed_run_of_same_score = FALSE;

    // Compute the Fisher Exact Test p-value.
    int t = i_threshold;
    increment_n_mult_tests();
    double logpv = getLogFETPvalue(n_pos_over[t], n_pos, n_neg_over[t], n_neg, FALSE);

    // Save best logp and best number of positive sites.
    if (logpv < model->logpv) {
      model->logpv = logpv;			// Best p-value.
      model->nsites_dis = n_pos_over[t];	// Best number of positive sites.
      model->neg_nsites_dis = n_neg_over[t];	// Best number of negative sites.
      model->threshold = sites[i_threshold].prob;	// score threshold
    }

  } // main loop

  // Put the positive sites back into model->maxima because will need them to set pY.
  // Make sure they are sorted so the best sites will be at top when we reset nsites_dis.
  myfree(model->maxima);
  model->maxima = maxima;

  // Free space.
  myfree(n_pos_over);
  myfree(n_neg_over);
  
} // find_best_sequence_enrichment_threshold_fet


/***********************************************************************/
/*
	find_best_local_enrichment_threshold

	1) Put the site(s) with highest probability in each sequence
	   (sorted) in model->maxima[].
	2) Copy the sorted positive sites to another array.
	3) Append the negative sites to model->maxima[] and sort them together.
	4) Find the probability threshold giving the best enrichment p-value.
	5) Restore the sorted positive sites to model->maxima.
*/
/***********************************************************************/
static void find_best_local_enrichment_threshold(
  MODEL *model,				/* the model */
  DATASET *pos_dataset,			/* the positive dataset */
  DATASET *neg_dataset			/* the negative dataset */
) {

  int i, i_thresh;

  BOOLEAN central = (pos_dataset->objfun == CE);

  // Put the positive sites into model->maxima (including ties).
  int n_sites = get_sites_for_model(TRUE, TRUE, model->w, model, pos_dataset);
  P_PROB sites = model->maxima;		// positive sites

  // Get the number of tied best sites for each sequence.
  int *n_ties = NULL;
  int n_seqs = pos_dataset->n_samples;
  Resize(n_ties, n_seqs, int);
  for (i=0; i<n_seqs; i++) n_ties[i] = 0;
  for (i=0; i<n_sites; i++) {
    int seq_no = sites[i].x;
    n_ties[seq_no]++;
  } // loop over maximal sites

  // Initialize a histogram of site counts.
  int n_bins = pos_dataset->max_slength - model->w + 1;
  double *hist = NULL;
  Resize(hist, n_bins, double);
  for (i=0; i<n_bins; i++) hist[i] = 0;
  
  //
  // For each possible score threshold:
  // 	1) create the site count histogram for sites above the threshold
  //	2) find the region with the best local enrichment
  //
  ENRICHMENT_STATS *best_value = NULL;
  double best_score = 0;
  for (i_thresh=0; i_thresh<n_sites; i_thresh++) {	// loop over score thresholds

    // Add current site to site count histogram.
    int seq_no = sites[i_thresh].x;
    int i_pos = sites[i_thresh].y;
    double score = sites[i_thresh].prob;
    double weight = 1.0/n_ties[seq_no];			// spread count evenly among ties
    hist[i_pos] += weight;

    // Continue until new score found (or at last site).
    if (i_thresh+1 < n_sites && score == sites[i_thresh+1].prob) continue;

    // Find the region with the best local enrichment.
    ENRICHMENT_STATS *value = 
      get_most_enriched_region_from_histogram(hist, model->w, pos_dataset->max_slength, central);

    // Save result if best so far.
    if (!best_value || value->log_pvalue < best_value->log_pvalue) {
      SWAP(ENRICHMENT_STATS *, value, best_value);
      best_score = score;
    }
    myfree(value);
  
  } // loop over score thresholds

//FIXME
fprintf(stderr, "\nBEST region: left %d right %d in %d out %d thresh %.3f p_succ %.4f logp %.2e\n", 
  best_value->first, best_value->last, best_value->count, best_value->neg_count, best_score, best_value->p_success, best_value->log_pvalue);

  // Put the best result in the model.
  model->logpv = best_value->log_pvalue;	// Best p-value.
  model->threshold = best_score;		// score threshold

  // Put the positive sites (without ties) back into model->maxima 
  // because we will need them to set pY.
  //   1) Put the positive sites into model->maxima without ties.
  OBJTYPE objfun_sav = pos_dataset->objfun;
  pos_dataset->objfun = DSE;		// fake out -- no ties
  n_sites = get_sites_for_model(TRUE, TRUE, model->w, model, pos_dataset);
  pos_dataset->objfun = objfun_sav;
  //   2) Reset model->nsites_dis to last site above score threshold.
  sites = model->maxima;		// new positive sites
  for (i_thresh=0; i_thresh<n_sites; i_thresh++) {	// loop over score thresholds
    if (sites[i_thresh].prob < best_score) break;
  }
  // Note: these two numbers are not the ones used to compute the enrichment p-value!
  model->nsites_dis = i_thresh;
  model->neg_nsites_dis = best_value->neg_count;	// Best number of negative sites.
  
  // Free space.
  myfree(n_ties);
  myfree(hist);
  myfree(best_value);
  
} // find_best_local_enrichment_threshold


/***********************************************************************/
/*
	find_best_enrichment_threshold
*/
/***********************************************************************/
static void find_best_enrichment_threshold(
  MODEL *model,				/* the model */
  DATASET *pos_dataset,			/* the positive dataset */
  DATASET *neg_dataset			/* the negative dataset */
) {

  if (pos_dataset->objfun==CE || pos_dataset->objfun==LE) {
   find_best_local_enrichment_threshold(model, pos_dataset, neg_dataset);
  } else if (pos_dataset->objfun==DSE) {
   if (pos_dataset->use_fet_in_discretize) {
     find_best_sequence_enrichment_threshold_fet(model, pos_dataset, neg_dataset);
   } else {
     find_best_sequence_enrichment_threshold_rank_sum(model, pos_dataset, neg_dataset);
   }
  } else {
    die("find_best_enrichment_threshold not implemented for objective function %s\n", pos_dataset->objfun_str); 
  }

} // find_best_enrichment_threshold


/***********************************************************************/
/*
	discretize_enrichment

	1) Round the model.
	2) Find best probability threshold based on enrichment E-value.
	3) Recreate model from sites with probability over threshold.
        4) Find new threshold based on this new model.
*/
/***********************************************************************/
static double discretize_enrichment(
  MODEL *model,				/* the model */
  DATASET *pos_dataset,			/* the positive dataset */
  DATASET *neg_dataset			/* the negative dataset */
) {
  double log_n_mult_tests;		// number of multiple tests
  int w = model->w;

  // Round the motif to have n discrete possible probabilities for each letter.
  if (pos_dataset->round > 1) {
    // FIXME: the E-values are way to conservative using this approach!!!
    int n = pos_dataset->round;
    double pseudo = 0.1;
    round_model(model, pos_dataset, pos_dataset->round, pseudo);

    // The number of distinct PWM columns is C(alen+n-1, n).
    int num_distinct_columns_dna[] = {0, 4, 10, 20, 35, 56, 84};
    int num_distinct_columns_protein[] = {0, 20, 210, 1540, 8855, 42504, 177100};
    if (pos_dataset->dna) {
      double alen = num_distinct_columns_dna[n];	// effective alphabet size
      if (model->invcomp) {			// adjust for palindromes
	double n_palindromes = (w%2==0) ? pow(alen, (w/2)) : 0;
	log_n_mult_tests = log( pow(alen, w)/2 + n_palindromes/2 );
      } else {
	log_n_mult_tests = w * log(alen);
      }
    } else {
      double alen = num_distinct_columns_protein[n];	// effective alphabet size
      log_n_mult_tests = w * log(alen);
    }
  } else {
    // FIXME: don't know yet how to set this properly!!!
    log_n_mult_tests = 0;
  }

  // Find best probability threshold.
  find_best_enrichment_threshold(model, pos_dataset, neg_dataset);

  // Convert sites over threshold into a new model.
  set_z(model, pos_dataset);
  m_step(model, pos_dataset, pos_dataset->priors, pos_dataset->wnsites);
  convert_theta_to_log(model, pos_dataset);

  // Find best probability threshold.
  find_best_enrichment_threshold(model, pos_dataset, neg_dataset);

  // Set model log(E-value), adjusting for the number of possible alignments.
//FIXME
  //log_n_mult_tests = get_log_nalign(model->mtype, model->w, model->nsites_dis, pos_dataset->invcomp && !pos_dataset->pal, pos_dataset);
  model->logev = model->logpv + log_n_mult_tests;	// Best E-value.

  // Return.
  return(model->nsites_dis);

} // discretize_enrichment


/***********************************************************************/
/*
	discretize	

	New MEME mode:
	==============

	Search over the score threshold to determine the threshold 
	giving the best enrichment E-value for the motif.


	MEME Classic mode:
	==================

	Search over width and offset of motif to minimize E-value of
	log likelihood ratio.  

		1) get best nsites using E-value
		2) calculate p-value of each column of motif
		3) shorten using p-value
		4) get best nsites using E-value


	Both modes:
	===========

	Sets z to 1.0 for sites, 0 for non-sites in dataset.
	Sets w, nsites_dis, maxima and sig in model.

	Returns the optimum number of sites.
*/
/***********************************************************************/
double discretize(
  MODEL *model,				/* the model */
  DATASET *pos_dataset,			/* the positive dataset */
  DATASET *neg_dataset			/* the negative dataset */
) {

  if (pos_dataset->meme_classic) {
    return(discretize_llr(model, pos_dataset));
  } else {
    return(discretize_enrichment(model, pos_dataset, neg_dataset));
  }

} // discretize


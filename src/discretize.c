/*#define DEBUG*/
/***********************************************************************
*								       *
*	MEME++							       *
*	Copyright 2000-2015, The Regents of the University of California    *
*	Author: Timothy L. Bailey				       *
*								       *
***********************************************************************/
#include "meme.h"
#include "dpalign.h"
#include "fisher_exact.h"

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

// For sorting column indices by column RE.
typedef struct pair {int ind; double re;} PAIR;
static int pairCompare(PAIR *e1, PAIR *e2) {
  // compares the RE of two pairs (used for ascending qsort order)
  return (e1->re < e2->re) ? -1 : (e1->re > e2->re) ? 1 : e1->ind - e2->ind;
}

// Keep around between invocations.
static THETA saved_theta = NULL;

/***********************************************************************/
/*
	debug_print_maxima
*/
/***********************************************************************/
static void debug_print_maxima(
  int n_maxima,
  MODEL *model
)
{
#ifdef DEBUG
#ifdef PARALLEL
#undef printf
#endif
  int i;
  printf("\n");
  for (i=0; i<n_maxima; i++) {
    int x = model->maxima[i].x;
    int y = model->maxima[i].y;
    BOOLEAN neg = model->maxima[i].negative;
    int rank = model->maxima[i].rank;
    double prob = model->maxima[i].prob;
    printf("max %d %15.12f x %d y %d set %s rank %d\n", 
      i+1, prob, x, y, neg ? "control" : "primary", rank);
  }
  fflush(stdout);
#ifdef PARALLEL
#define printf if (mpMyID() == 0) printf
#endif
#endif
} // debug_print_maxima

/***********************************************************************/
/*
	get_best_nsites

	Find the value of nsites that minimizes the significance of the
	log likelihood ratio (classic) or Fisher exact test.
	If using Fisher exact test, choose largest LLR to break ties on
	significance.

	Returns nsites; sets the column scores, best log p-value,
        best log e-value and its LLR.
*/
/***********************************************************************/
static int get_best_nsites (
  MODEL *model,					/* the model */
  DATASET *dataset,				/* the dataset */
  int min_nsites,				/* minimum sites */
  int max_nsites,				/* minimum sites */
  int w, 	 				/* width of motif */
  int n_maxima,					/* number of maxima */
  int n_neg_maxima,				/* for use with ranks */
  P_PROB maxima,				/* the maxima positions */
  double *col_scores,				/* column scores */
  double *best_log_pv,				/* best p-value */
  double *best_log_ev,				/* best E-value */
  double *best_llr				/* LLR of best p-value */
)
{
  int i;
  MOTYPE mtype = model->mtype;			/* type of model */
  int n_nsites; 				/* number of different nsites */
  int nsites;					/* optimal number of sites */
  S_POINT *s_points = NULL;			/* for use with align_top...*/
  BOOLEAN classic = (dataset->objfun==Classic);	// Classic meme

  // Return p-value = 1 if min_nsites too large.
  if (min_nsites > n_maxima) {
    *best_log_pv = *best_log_ev = *best_llr = 0;
    return min_nsites;
  }

  /* limit maximum nsites */
  max_nsites = MIN(n_maxima, max_nsites);	
  n_nsites = max_nsites-min_nsites+1;	

  /* create array for use by align_top_subsequences */
  Resize(s_points, n_nsites, S_POINT);

  /* initialize the s_points for all widths in range [min_nsites,max_nsites] */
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
     align the top nsites sorted subsequences and compute the 
     log_pop or LLR function on each alignment with nsites in [min_nsites,max_nsites]
  */
  // NOTE: If not Classic, I think this call is only needed to get the LLR.
  (void) align_top_subsequences(mtype, w, dataset, 0, 0, 0, 0, n_nsites, 
    n_maxima, maxima, col_scores, s_points);

  /* 
     determine the significance of the score for each number of 
     sites and chose the number of sites to minimize it 
  */
  *best_llr = -BIG;
  *best_log_ev = BIG;
  nsites = 0;
  for (i=0; i<n_nsites; i++) {			/* nsites */
    double score = s_points[i].score;		/* Classic: -log_pop; Otherwise: llr */
    int N = s_points[i].nsites0;
    double wN = s_points[i].wgt_nsites; 
    double log_pv, log_ev;
    if (classic) {
      log_ev = get_log_sig(score, model->mtype, w, wN, N, model->invcomp,
        model->pal, dataset);
      log_pv = log_ev;				// FIXME: not real p-value
    } else {
      int rank = model->maxima[N-1].rank;
      int pos = n_maxima;
      int neg = n_neg_maxima;
      int pos_succ = N;
      int neg_succ = rank - N;
      // Fisher Exact test.
      log_pv = getLogFETPvalue(pos_succ, pos, neg_succ, neg, 1);
      log_ev = log_pv;
//FIXME
//      fprintf(stdout, "w %d pos_succ %d pos %d neg_succ %d neg %d log_pv %g pv %g LLR %g log_ev %g\n",
//        w, pos_succ, pos, neg_succ, neg, log_pv, exp(log_pv), score, log_ev);
    }

    RND(log_pv, RNDDIG, log_pv);
    RND(log_ev, RNDDIG, log_ev);

    if (TRACE) printf("w %d N %d wN %f log_ev %f \n", w, N, wN, log_ev);

    /* save EV if best so far, breaking ties using LLR */
    if ( 
      (classic && RNDEPS < *best_log_ev - log_ev) ||
      (log_ev < *best_log_ev) ||
      (log_ev == *best_log_ev && score > *best_llr) ) { 
      nsites = N;				/* number of sites */
      *best_log_pv = log_pv;
      *best_log_ev = log_ev;
//FIXME: what should this be?
      *best_llr = score;
    }

  } /* nsites */

  myfree(s_points);

  return nsites;
} /* get_best_nsites */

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
//FIXME
if (maxima[i].negative) printf("NSITE %d is a negative !\n", i);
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
static void set_pY(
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

/***********************************************************************/
/*
	sort_maxima

	The maxima are based on the Z array (probability that a position
	is a site.  In order to sort the maxima, we assign their "prob"
	field either Z (classic) or the LLR of the site (otherwise).

        Sets the ranks of the positive maxima and removes the control 
	maxima if there are any.
*/
/***********************************************************************/
static void sort_maxima(
  MODEL *model,				/* the model */
  DATASET *dataset,			/* the primary dataset */
  DATASET *control,			/* the control dataset */
  int n_pos_maxima,			/* number of possible sites */
  int n_neg_maxima			/* number of possible control sites */
)
{
  int i, j;
  BOOLEAN invcomp = model->invcomp;     	/* reverse complement strand */
  int n_maxima = n_pos_maxima + n_neg_maxima;	// total possible real/control sites

  //
  // Set the "prob" field in the maxima.  Use:
  //   mtype == Tcm : z_i of site
  //   otherwise: erased LLR of the site
  //
  for (i=0; i<n_maxima; i++) {
    int x = model->maxima[i].x;
    BOOLEAN neg = model->maxima[i].negative;
    SAMPLE *s = neg ? control->samples[x] : dataset->samples[x];
    int y = model->maxima[i].y;
    double score;
    if (model->mtype == Tcm) {
      double *zi = s->z;			// Zi[j], j in [-lseq...+lseq]
      int j = y + 1;				// Z_i = j
      score = invcomp ? MIN(1.0,Zi(-j)+Zi(j)) : Zi(j);
    } else {
      // Use the (erased) LLR of sites for sorting maxima.
      int w = model->w;
      double *lcb = s->logcumback;		/* log cumulative bkg. probability */
      THETA logtheta1 = model->logtheta;	/* motif log(theta) */
      double *not_o = s->not_o;			/* Pr(V_ij = 1) */
      double init = -Log_back(lcb, y, w) + LOG(not_o[y]);
      double llr = init;
//FIXME 
//printf("INIT %d y %d llr %f not_o[y] %f lcb %f neg %d\n", i, y, llr, not_o[y], Log_back(lcb, y, w), neg);
      for (j=0; j<w; j++) llr += logtheta1(j, (int) s->res[y+j]);
      // negative strand
      if (invcomp) {
        double llr_rc = init;
        THETA logtheta1_rc = model->logtheta_rc;/* motif log(theta) rev. comp. */
        for (j=0; j<w; j++) llr_rc += logtheta1_rc(j, (int) s->res[y+j]);
        llr = MAX(llr, llr_rc);
      }
      score = llr;
    }
    RND(score, 11, model->maxima[i].prob);
  }

  //
  // Sort the maxima by "prob" which contains Z or LLR of maxima.
  //
  qsort((char *) model->maxima, n_maxima, sizeof(p_prob), pY_compare);

  //
  // Set the ranks of the positive maxima and remove the control maxima if any
  //
  if (n_neg_maxima > 0) {
    for (i=j=0; i<n_maxima; i++) {
      //FIXME
//     printf("sorted maxima: i %d prob %g type %s\n", i, model->maxima[i].prob, model->maxima[i].negative ? "neg" : "pos") ;
      if (! model->maxima[i].negative) {
	model->maxima[i].rank = i+1;
	model->maxima[j++] = model->maxima[i];
      }
    }
  }

  debug_print_maxima(n_pos_maxima, model);

} // sort_maxima


/***********************************************************************/
/*
	get_column_re_list

  Return a list of (col_num, col_re) ordered by col_re,
  where col_re is the relative entropy of the motif column.
*/
/***********************************************************************/
  PAIR *get_column_re_list(
    MODEL *model, 
    DATASET *dataset
)
{
  int i;

  // Get the relative entropy (RE) of each motif column.
  calc_entropy(model, dataset);
  PAIR *pairs = NULL;
  Resize(pairs, model->w, PAIR);

  // Set up the index/RE pairs for sorting.
  for (i=0; i< model->w; i++) {
    pairs[i].ind = i;
    pairs[i].re = model->rentropy[i];
  }

  // Sort column indices by increasing column RE.
  qsort((void *)pairs, model->w, sizeof(PAIR), (void *)pairCompare);

  return(pairs);

} // get_column_re_list

/***********************************************************************/
/*
	diff_set_pY

	Determine the set of columns to mask, masking
	some number of lowest relative entropy columns
	to the uniform distribution.
	Shift the motif (and shorten it) so that 
	there are no masked columns on the flanks.
	Do an E_STEP on both the primary and control datasets.
	Initialize pY from Z for both datasets.

	Sets model->theta to the selected range of columns
	with masked internal columns containing their original values.
	Sets model->w to the new width.

	Returns the best offset of the original motif.
*/
/***********************************************************************/
static int diff_set_pY(
  MODEL *model,				/* the model */
  DATASET *dataset,			/* the dataset */
  DATASET *neg_dataset,			/* the control dataset */
  double (*E_STEP)(MODEL *, DATASET *)	// E_STEP function
)
{
  int i, j;
  int min_w = model->min_w;			/* minimum width */
  BOOLEAN invcomp = model->invcomp;     	/* reverse complement strand */
  BOOLEAN pal = model->pal;     		/* force DNA palindromes */
  int alength = dataset->alength;		// alphabet length

  // Save a copy of the motif.
  THETA theta = model->theta;			//theta of motif
  if (saved_theta == NULL) {
    create_2array(saved_theta, double, model->max_w+1, alength+1);
  }
  copy_theta(theta, saved_theta, model->w, alength);

  //
  // Get a list of (col_num, col_re) ordered by col_re,
  // where col_re is the relative entropy of the motif column.
  //
  PAIR *pairs = get_column_re_list(model, dataset);

  //
  // Decide how many hi-RE columns to keep and hence the motif width.
  //
  //int n_mask = model->w - (6 + floor((model->w-6)/3));
  //int n_keep = ceil(2 * sqrt(model->w));
  //int n_keep = min_w + ceil(sqrt(model->w));
  //int n_keep = ceil(sqrt(model->w));
  //int n_keep = min_w + 2*ceil(sqrt(model->w));
  //int n_keep = min_w + ceil(sqrt(model->w - min_w));
  int n_keep = min_w + floor((model->w - min_w)/3);
  // Use sqrt(2) progression just like start widths in starts.c.
  int prev_w = (int) (model->w/sqrt(2) + 0.5);	// prev w in progression
  // Make sure all smaller widths are reachable.
  if (n_keep > prev_w + 1) n_keep = prev_w + 1;
  // Make sure not keeping too many.
  if (n_keep > model->w) n_keep = model->w;
  // Make sure not keeping too few.
  if (n_keep < model->min_w) n_keep = model->min_w;	
  // How many columns to mask:
  int n_mask = model->w - n_keep;
  //FIXME
  //printf("n_keep = %d n_mask = %d model->w %d\n", n_keep, n_mask, model->w);

  // Mask non-selected, low-RE columns.
  for (i=0; i<n_mask; i++) {
    int index = pairs[i].ind;
    for (j=0; j<alength; j++) theta(index, j) = 1.0/alength;
  }

  // Get the start and end indices of the non-masked columns.
  int small_index = model->w - 1;
  int big_index = 0;
  for (i=model->w-1; i>=n_mask; i--) {
    int index = pairs[i].ind;
    if (index < small_index) small_index = index;
    if (index > big_index) big_index = index;
  }
  myfree(pairs);

  // Shift model and set new width (contains only non-masked columns).
  if (n_mask > 0) {
    int new_w = big_index - small_index + 1;
    // Increase width of motif to at least min_w, centering.
    if (new_w < min_w) {
      int left_margin = small_index;
      int right_margin = model->w - big_index - 1;
      while (new_w < min_w) {
	// Increase and center.
	if (left_margin >= right_margin) {
	  left_margin = --small_index;
	} else {
	  right_margin = model->w - (++big_index) - 1;
	}
	new_w++;
      }
    }
    if (small_index > 0) copy_theta(model->theta+small_index, model->theta, new_w, alength);
    model->w = new_w;
  }

  // E_STEP on the primary dataset.
  get_not_o(dataset, model->w);			// Already set during EM.
  model->ll = E_STEP(model, dataset);		// set z using masked model
  set_pY(model->w, invcomp, pal, dataset, 0);

  // E_STEP on the control dataset.
  get_not_o(neg_dataset, model->w);		// Not set yet so initialize.
  E_STEP(model, neg_dataset);
  set_pY(model->w, invcomp, pal, neg_dataset, 0);

  // Restore the unmasked span of the original model's theta matrix.
  copy_theta(saved_theta+small_index, model->theta, model->w, alength);

  return(small_index);
} // diff_set_pY

/***********************************************************************/
/*
	meme_mHG

	Do an E_STEP on both a holdout set.
	Do an E_STEP on the control set.
	Initialize pY from Z for both datasets.
	Find the best value of sites.

	Returns the best number of sites and the log(p-value)
	and LLR of that p-value.
*/
/***********************************************************************/
static int meme_mHG(
  MODEL *model,				/* the model */
  DATASET *primary,			/* the primary dataset */
  DATASET *control,			/* the control dataset */
  double (*E_STEP)(MODEL *, DATASET *),	// E_STEP function
  BOOLEAN primary0,			// include group 0 in primary
  BOOLEAN primary1,			// include group 1 in primary
  BOOLEAN primary2,			// include group 2 in primary
  BOOLEAN control0,			// include group 0 in control
  BOOLEAN control1,			// include group 1 in control
  BOOLEAN control2,			// include group 2 in control
  int min_nsites,			/* minimum nsites */
  int max_nsites,		 	/* maximum nsites */
  double *log_pv,			/* log p-value of score */
  double *llr				// LLR of best p-value
)
{
  int i, j;
  BOOLEAN invcomp = model->invcomp;     	/* reverse complement strand */
  BOOLEAN pal = model->pal;     		/* force DNA palindromes */
  MOTYPE mtype = model->mtype;			/* type of model */
  int alength = primary->alength;		// alphabet length
  double col_scores[MAXSITE];			/* column scores */

  // E_STEP on primary dataset.
  get_not_o(primary, model->w);
  model->ll = E_STEP(model, primary);		// set z using masked model
  set_pY(model->w, invcomp, pal, primary, 0);

  // E_STEP on the control dataset.
  if (control != primary) {
    get_not_o(control, model->w);		// Not set yet so initialize.
    E_STEP(model, control);
    set_pY(model->w, invcomp, pal, control, 0);
  }

  //
  // get the possible sites (maxima) in the primary and control datasets
  //
  // Primary:
  set_seq_groups_to_include(primary, primary0, primary1, primary2);
  int n_pos_maxima = get_max(mtype, primary, FALSE, model->w, model->maxima, invcomp, FALSE);
  restore_seq_groups_to_include(primary);
  // Control:
  set_seq_groups_to_include(control, control0, control1, control2);
  int n_neg_maxima = get_max(mtype, control, TRUE, model->w, (model->maxima)+n_pos_maxima, invcomp, FALSE);
  restore_seq_groups_to_include(control);

//FIXME
printf ("\nmeme_mHG: min_nsites %d max_nsites %d n_pos_max %d n_neg_maxima %d\n", 
  min_nsites, max_nsites, n_pos_maxima, n_neg_maxima);

  //
  // sort all maxima (in both datasets together) by site LLR (in Z)
  // rank the positive maxima
  // remove the control maxima
  //
  sort_maxima(model, primary, control, n_pos_maxima, n_neg_maxima);

  //
  // Get the best number of sites using the holdout positives vs control.
  //
  return get_best_nsites(model, primary, min_nsites, max_nsites,
      model->w, n_pos_maxima, n_neg_maxima, model->maxima, col_scores, log_pv, log_pv, llr);
} // meme_mHG

/***********************************************************************/
/*
	classic_get_width_and_nsites

	Adjust the width of the motif by
		1) using the multiple alignment trim procedure	
		2) optimizing E-value over all subsets of columns

	Updates the best motif information into the model.

	Returns the best starting offset.
*/
/***********************************************************************/
static int classic_get_width_and_nsites(
  MODEL *model,				/* the model */
  DATASET *dataset, 			/* the dataset */
  double (*E_STEP)(MODEL *, DATASET *)	// E_STEP function
)
{
  int i, w, ini_w, best_w, min_w, max_w, ma_w, ma_off;
  int n_maxima; 				/* number of possible sites */
  int min_nsites = model->min_nsites;		/* minimum nsites */
  int max_nsites = model->max_nsites;		/* maximum nsites */
  BOOLEAN invcomp = model->invcomp;     	/* reverse complement strand */
  BOOLEAN pal = model->pal;     		/* force DNA palindromes */
  MOTYPE mtype = model->mtype;			/* type of model */
  double col_scores[MAXSITE];			/* column scores */
  double log_pop;				/* log product of p-values */
  double log_pv, best_log_pv;			/* log p-value of motif */
  double log_ev;				/* log E-value of score */
  double llr;					// LLR of best E-value

  //
  // initialize pY from Z
  //
  set_pY(model->w, invcomp, pal, dataset, 0);

  // Don't include the PSP probabilities in log_not_o (used in get_max())
  // because z already takes them into account.
  get_not_o(dataset, model->w);

  //
  // Get the maxima.
  //
  n_maxima = get_max(mtype, dataset, FALSE, model->w, model->maxima, invcomp, FALSE);

  if (n_maxima < min_nsites) return 0; 		// Exit if not enough sites.

  //
  // Sort the maxima.
  //
  sort_maxima(model, dataset, NULL, n_maxima, 0);

  //
  // Set the minimum and maximum widths.
  //
  ini_w = best_w = model->w;			/* initial motif width */
  min_w = model->min_w;				/* minimum width */

  //
  // Get the best nsites using the full motif width.
  // 
  int best_nsites = (min_nsites==max_nsites) ? min_nsites :
    get_best_nsites(model, dataset, min_nsites, max_nsites, 
      model->w, n_maxima, 0, model->maxima, col_scores, &log_ev, &log_ev, &llr);

  //
  // Trim the alignment to include the minimum possible number of gaps
  //
  max_w = ma_w = ini_w;
  ma_off = 0;
  w = 0;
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

  //
  // Shorten the motif based on p-value of alignments.
  //
  /* 
    get the p-values of the columns given the best number of sites
    and the gap-trimmed width
  */
  (void) get_best_nsites(model, dataset, best_nsites, best_nsites,
    max_w, n_maxima, 0, model->maxima, col_scores, &log_ev, &log_ev, &llr);

  /* 
    find subsequence of columns with best p-value
  */
  best_log_pv = log_ev = BIG;
  int best_off = 0;
  for (w=min_w; w<=max_w; w++) {		/* width */
    int l_off;					/* left offset */

    for (l_off=0; l_off<=max_w-w; l_off++) {	/* left edge */

      /* get the product of column p-values */
      for (i=log_pop=0; i<w; i++) log_pop += col_scores[i+l_off];

      /* get the p-value of the pop */
      log_pv =
	get_log_sig(-log_pop, mtype, w, best_nsites, 0, invcomp, pal, dataset);

      if (TRACE) 
	printf(
	"ini_w %d ma_w %d w %d ma_off %d off %d log_pv %f init cons %*.*s\n", 
	ini_w, ma_w, w, ma_off, l_off, log_pv, w, w, model->cons0+l_off+ma_off);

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
    get_best_nsites(model, dataset, min_nsites, best_nsites,
      best_w, n_maxima, 0, model->maxima, col_scores, &log_ev, &log_ev, &llr);

  /* 
    set the best motif info in the model
  */
  model->w = best_w;				/* best width */
  model->nsites_dis = best_nsites;		/* after discretization */
  model->logpv = best_log_pv;			/* p-value */
  model->logev = log_ev;			/* E-value */
  model->llr = llr;				// LLR of best E-value

  return(best_off);
} // classic_get_width_and_nsites

/***********************************************************************/
/*
	diff_get_width_and_nsites

	Adjust the width of the motif by using a number
	of high relative entropy columns determined based
	on motif width.
	Determine the optimal nsites using the selective mHG test,
	which masks non-selected columns within the window
	spanned by the selected high-RE columns.

	Updates the best motif information into the model.

	Returns the best starting offset.
*/
/***********************************************************************/
static int diff_get_width_and_nsites(
  MODEL *model,				/* the model */
  DATASET *dataset,			/* the dataset */
  DATASET *neg_dataset,			/* the control dataset */
  double (*E_STEP)(MODEL *, DATASET *)	// E_STEP function
)
{
  int min_nsites = model->min_nsites;		/* minimum nsites */
  int max_nsites = model->max_nsites;		/* maximum nsites */
  double log_pv;				/* log p-value of score */
  double llr;					// LLR of best E-value

  //
  // Initialize pY (and set best motif width in model).
  //
  int offset = diff_set_pY(model, dataset, neg_dataset, E_STEP);

  //
  // Use the mHG test to determine the best number of sites.
  //
  int nsites = meme_mHG(model, dataset, neg_dataset, E_STEP, 
    TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,
    min_nsites, max_nsites, &log_pv, &llr);

  //
  // Update the model.
  //
  model->nsites_dis = (min_nsites==max_nsites) ? min_nsites : nsites;
  model->logpv = log_pv;			/* p-value */
  model->logev = log_pv;			/* E-value */
  model->llr = llr;				// LLR of best E-value

  return(offset);
} // diff_get_width_and_nsites

/***********************************************************************/
/*
	cv_get_width_and_nsites

	Use mHG on the holdout set to find the optimal number of 
	sites and E-value for motifs spanning each set of motif columns 
	bracketed by the first 2, 3, ..., w highest-RE columns.

	Updates the best motif information into the model.

	Returns the best starting offset.
*/
/***********************************************************************/
static int cv_get_width_and_nsites(
  MODEL *model,				/* the model */
  DATASET *dataset,			/* the dataset */
  DATASET *neg_dataset,			/* the control dataset */
  double (*E_STEP)(MODEL *, DATASET *)	// E_STEP function
)
{
  int i, w;
  int ini_w = model->w;				// initial motif width
  BOOLEAN pal = model->pal;     		/* force DNA palindromes */
  MOTYPE mtype = model->mtype;			/* type of model */
  int min_nsites = model->min_nsites;		/* minimum nsites */
  int max_nsites = model->max_nsites;		/* maximum nsites */
  int alength = dataset->alength;		// alphabet length
  double log_pv;				/* log p-value of score */
  double llr;					// LLR of best p-value

  // Save a copy of the motif.
  THETA theta = model->theta;			// theta of motif
  if (saved_theta == NULL) {
    create_2array(saved_theta, double, model->max_w+1, alength+1);
  }
  copy_theta(theta, saved_theta, model->w, alength);

  //
  // Get a list of (col_num, col_re) ordered by col_re,
  // where col_re is the relative entropy of the motif column.
  //
  PAIR *pairs = get_column_re_list(model, dataset);

  //
  // Find the best motif using mHG applied to each span of
  // high-RE columns and the holdout1 + conrol sets.
  //
  int small_index = model->w - 1;
  int big_index = 0;
  int best_start = 0;
  int best_end = 0;
  double best_log_pv = BIG;

  for (i=model->w-1; i>=0; i--) {
    int index = pairs[i].ind;
    if (index < small_index) small_index = index;
    if (index > big_index) big_index = index;
    int new_w = big_index - small_index + 1;

    // Motif width must be >= mininimum width
    if (new_w < model->min_w) continue;

    // Replace the motif with the new span of high-RE columns.
    if (small_index > 0) copy_theta(saved_theta+small_index, model->theta, new_w, alength);
    model->w = new_w;

    // 
    // Use mHG on the holdout1 set to determine nsites and E-value of motif.
    // Scale min/max nsites to account for relative size of holdout1.
    //
// FIXME: using mHG in OOPS mode here gives very poor results.
    // The p-value at nsites = nseqs tends to be 1!
    // Should we use the rank-sum test?  I've hacked it to allow the
    // the optimum number of sites to be used rather than s_min_nsites/s_max_nsites
    //int s_min_nsites = scale_min_nsites_to_group(dataset, 1, min_nsites);
    //int s_max_nsites = scale_max_nsites_to_group(dataset, 1, max_nsites);
    int nsites = meme_mHG(model, dataset, neg_dataset, E_STEP, 
      FALSE, TRUE, FALSE, TRUE, TRUE, TRUE,
      //s_min_nsites, s_max_nsites, &log_pv, &llr);
      1, max_nsites, &log_pv, &llr);

//FIXME:
printf("CV: ini_w %d start %d end %d w %d nsites %d log_pv %g llr %g\n", 
  ini_w, small_index, big_index, new_w, nsites, log_pv, llr);

    //
    // Save motif offset and E-value information if best found so far.
    //
    if (log_pv < best_log_pv) {
      best_start = small_index;
      best_end = big_index;
      best_log_pv = log_pv;
    }

    // Done if span is same as initial motif width;
    if (new_w == ini_w) break;
  }
  myfree(pairs);

  //
  // Update the model width and theta with the best (sub)-motif columns.
  //
  int best_w = model->w = best_end - best_start + 1; 
  if (best_start > 0) copy_theta(saved_theta+best_start, model->theta, best_w, alength);
//FIXME
printf("FOUND W using holdout1: ini_w %d w %d offset %d logpv %g\n", ini_w, model->w, best_start, best_log_pv);

  //
  // Get the p-value of the motif using the holdout2 + control sets.
  //
//FIXME: same comment as for the call to meme_mHG above.
  //int s_min_nsites = scale_min_nsites_to_group(dataset, 2, min_nsites);
  ////int s_max_nsites = scale_max_nsites_to_group(dataset, 2, max_nsites);
  (void) meme_mHG(model, dataset, neg_dataset, E_STEP, 
    FALSE, FALSE, TRUE, TRUE, TRUE, TRUE,
    //s_min_nsites, s_max_nsites, &log_pv, &llr);
    1, max_nsites, &log_pv, &llr);
  model->logpv = log_pv;			/* p-value */
  model->logev = log_pv;			/* E-value */
  model->llr = llr;				// LLR of best p-value
//FIXME
printf("FOUND p-value using holdout2: ini_w %d w %d offset %d logpv %g llr %g\n", ini_w, model->w, best_start, log_pv, llr);
  
  //
  // Get the best nsites and all the maxima using all the primary samples and control set.
  //
  model->nsites_dis = meme_mHG(model, dataset, neg_dataset, E_STEP, 
    TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,
    min_nsites, max_nsites, &log_pv, &llr);
//FIXME
  //model->nsites_dis = (min_nsites==max_nsites) ? min_nsites : nsites;
printf("FOUND nsites using ALL: ini_w %d w %d offset %d logpv %g llr %g nsites %d\n", ini_w, model->w, best_start, model->logpv, model->llr, model->nsites_dis);

  // Return offset from original motif.
  return(best_start);
} // cv_get_width_and_nsites

/***********************************************************************/
/*
	nz_get_width_and_nsites

	Use mHG on the holdout set to find the optimal number of 
	sites and E-value for motifs spanning each set of motif columns 
	bracketed by the first 2, 3, ..., w highest-RE columns.

	Updates the best motif information into the model.

	Returns the best starting offset.
*/
/***********************************************************************/
static int nz_get_width_and_nsites(
  MODEL *model,				/* the model */
  DATASET *dataset,			/* the dataset (including noise) */
  double (*E_STEP)(MODEL *, DATASET *)	// E_STEP function
)
{
  int i, w;
  int ini_w = model->w;				// initial motif width
  BOOLEAN pal = model->pal;     		/* force DNA palindromes */
  MOTYPE mtype = model->mtype;			/* type of model */
  int min_nsites = model->min_nsites;		/* minimum nsites */
  int max_nsites = model->max_nsites;		/* maximum nsites */
  int alength = dataset->alength;		// alphabet length
  double log_pv;				/* log p-value of score */
  double llr;					// LLR of best p-value

  // Save a copy of the motif.
  THETA theta = model->theta;			// theta of motif
  if (saved_theta == NULL) {
    create_2array(saved_theta, double, model->max_w+1, alength+1);
  }
  copy_theta(theta, saved_theta, model->w, alength);

  //
  // Get a list of (col_num, col_re) ordered by col_re,
  // where col_re is the relative entropy of the motif column.
  //
  PAIR *pairs = get_column_re_list(model, dataset);

  //
  // Find the best motif using mHG applied to each span of
  // high-RE columns and the holdout1 + conrol sets.
  //
  int small_index = model->w - 1;
  int big_index = 0;
  int best_start = 0;
  int best_end = 0;
  int best_nsites = 0;
  double best_log_pv = BIG;
  double best_llr = -BIG;
  int n_tests = 0;

//FIXME:
  //BOOLEAN skip_second_mHG = TRUE;
  BOOLEAN skip_second_mHG = FALSE;

  for (i=model->w-1; i>=0; i--) {
    int index = pairs[i].ind;
    if (index < small_index) small_index = index;
    if (index > big_index) big_index = index;
    int new_w = big_index - small_index + 1;

    // Motif width must be >= mininimum width
    if (new_w < model->min_w) continue;

    // Replace the motif with the new span of high-RE columns.
    if (small_index > 0) copy_theta(saved_theta+small_index, model->theta, new_w, alength);
    model->w = new_w;

    // 
//FIXME: Use both control groups?
    // Use mHG on primary group 0 vs primary group 1 to determine the score of the motif.
    // Scale min/max nsites to account for relative size of holdout1.
    //
    // Should we use the rank-sum test for OOPS?  I've hacked it to allow the
    // the optimum number of sites to be used rather than s_min_nsites/s_max_nsites
//FIXME: Use both control groups and skip second mHG?
    int nsites;
    if (skip_second_mHG) {		// Use primary groups 1 and 2 as control
      nsites = meme_mHG(model, dataset, dataset, E_STEP, 
	TRUE, FALSE, FALSE, FALSE, TRUE, TRUE,
	min_nsites, max_nsites, &log_pv, &llr);
    } else {				// Use primary group 1 as control
      nsites = meme_mHG(model, dataset, dataset, E_STEP, 
        TRUE, FALSE, FALSE, FALSE, TRUE, FALSE,
        min_nsites, max_nsites, &log_pv, &llr);
    }
    n_tests += max_nsites-min_nsites+1;		// number of multiple tests

//FIXME:
printf("NZ: i %d  ini_w %d start %d end %d w %d nsites %d log_pv %g llr %g\n", 
  i, ini_w, small_index, big_index, new_w, nsites, log_pv, llr);

    //
    // Save motif offset, nsites and p-value information if best found so far.
    //
    if (log_pv < best_log_pv) {
      best_start = small_index;
      best_end = big_index;
      best_nsites = nsites;
      best_log_pv = log_pv;
    }

    // Done if span is same as initial motif width;
    if (new_w == ini_w) break;
  }
  myfree(pairs);

  //
  // Update the model width and theta with the best (sub)-motif columns.
  //
  int best_w = model->w = best_end - best_start + 1; 
  if (best_start > 0) copy_theta(saved_theta+best_start, model->theta, best_w, alength);
  if (skip_second_mHG) {
    // Use the score of the best motif as an unadjusted p-value and adjust it.
    double log_n_tests = log(n_tests);
    // FIXME: this makes p-value depend on number of tests
    model->logpv = LOGEV(log_n_tests, best_log_pv); /* adjusted p-value */
    model->logev = best_log_pv + log_n_tests;	/* E-value */
    model->llr = best_llr;			// LLR of best p-value
    model->nsites_dis = best_nsites;		// nsites
    //FIXME
    printf("FOUND NSITES and W using noise1: ini_w %d w %d offset %d nsites %d logpv %g adjlogpv %g ntests %d logev %g\n", ini_w, model->w, best_start, best_nsites, best_log_pv, model->logpv, n_tests, model->logev);

  } else {
    //FIXME
    printf("FOUND NSITES and W using noise1: ini_w %d w %d offset %d nsites %d logpv %g logev %g\n", ini_w, model->w, best_start, best_nsites, best_log_pv, model->logev);
  }
//FIXME
printf("FOUND NSITES and W using noise1: ini_w %d w %d offset %d nsites %d logpv %g adjlogpv %g ntests %d logev %g\n", ini_w, model->w, best_start, best_nsites, best_log_pv, model->logpv, n_tests, model->logev);

  if (! skip_second_mHG) {
    //
    // Get the p-value of the motif using mHG on primary group 0 vs primary group 2
    // but only allowing the best value of nsites found above to avoid multiple tests in mHG.
    //
    (void) meme_mHG(model, dataset, dataset, E_STEP, 
      TRUE, FALSE, FALSE, FALSE, FALSE, TRUE,
      best_nsites, best_nsites, &log_pv, &llr);

    model->logpv = log_pv;			/* p-value */
    model->logev = log_pv;			/* E-value */
    model->llr = llr;				// LLR of best p-value
    //FIXME
    printf("FOUND 2 p-value using noise2: ini_w %d w %d offset %d logpv %g llr %g\n", ini_w, model->w, best_start, log_pv, llr);
  }

  //
  // Get the maxima that EM will use to build the final model
  // using primary group 0 vs. primary groups 1 and 2.
  //
  if (skip_second_mHG) {
    // Discard the nsites, log_pv and log_llr.
    (void) meme_mHG(model, dataset, dataset, E_STEP, 
      TRUE, FALSE, FALSE, FALSE, TRUE, TRUE,
      min_nsites, max_nsites, &log_pv, &llr);
//FIXME
printf("FOUND NSITES using ALL: ini_w %d w %d offset %d new logpv %g new llr %g new nsites %d\n", ini_w, model->w, best_start, log_pv, llr, model->nsites_dis);

  } else {
    // Use the best value of nsites as determined by this mHG but
    // discard the log_pv and log_llr.
    model->nsites_dis = meme_mHG(model, dataset, dataset, E_STEP, 
      TRUE, FALSE, FALSE, FALSE, TRUE, TRUE,
      min_nsites, max_nsites, &log_pv, &llr);
//FIXME
printf("FOUND NSITES using ALL: ini_w %d w %d offset %d old logpv %g new logpv %g new llr %g old nsites %d new nsites %d\n", ini_w, model->w, best_start, model->logpv, log_pv, llr, best_nsites, model->nsites_dis);
  }
  // Return offset from original motif.
  return(best_start);
} // nz_get_width_and_nsites

/***********************************************************************/
/*
	discretize	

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
void discretize(
  MODEL *model,				/* the model */
  DATASET *dataset,			/* the dataset */
  DATASET *neg_dataset,			/* the control dataset */
  double (*E_STEP)(MODEL *, DATASET *)	// E_STEP function
)
{
  int i, j;
  MOTYPE mtype = model->mtype;			/* type of model */
  OBJTYPE objfun = dataset->objfun;		// objective function
  BOOLEAN classic = (objfun==Classic);		// Classic meme

  /* 
    set initial and minimum allowed widths
  */
  int ini_w = model->w;				/* initial motif width */
  int min_w = model->min_w;			/* minimum width */

  /* 
    create space for the maxima from both datasets
  */
  int n_maxima = (mtype==Tcm) ? ps(dataset, min_w) : dataset->n_samples;
  if (objfun != Classic && objfun != NZDifferential) {
    n_maxima += (mtype==Tcm) ? ps(neg_dataset, min_w) : neg_dataset->n_samples;
  }
//FIXME
printf("\nnsamples %d n_maxima %d\n", dataset->n_samples, n_maxima);
  Resize(model->maxima, n_maxima, p_prob);

  /* 
    Get best width and nsites for motif.
  */
  int best_off = 0;
  if (classic) {
    best_off = classic_get_width_and_nsites(model, dataset, E_STEP);
  } else if (objfun==Differential) {
    best_off = diff_get_width_and_nsites(model, dataset, neg_dataset, E_STEP);
  } else if (objfun==CVDifferential) {
    best_off = cv_get_width_and_nsites(model, dataset, neg_dataset, E_STEP);
  } else if (objfun==NZDifferential) {
    best_off = nz_get_width_and_nsites(model, dataset, E_STEP);
  } else {
    fprintf(stderr, "\nUnknown type of objective function.\n");
    exit(1);
  }
//FIXME
printf("FINAL: ini_w %d w %d nsites %d log_pv %g log_ev %g\n", 
  ini_w, model->w, model->nsites_dis, model->logpv, model->logev);

  //
  // Discretize the sites in Z from the maxima stored in the model.
  //
  set_z(model, dataset);

  if (TRACE) {
    int w = model->w;
    printf( 
      "ini_w %d w %d off %d nsites %d pv %9.2e EV %9.2e cons %*.*s %s\n",
      ini_w, w, best_off, model->nsites_dis, exp(model->logpv), 
      exp(model->logev), w, w, (model->cons0)+best_off, model->cons0);
  }

} /* discretize */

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


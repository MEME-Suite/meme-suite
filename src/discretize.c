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
	get_best_nsites

	Find the value of nsites that minimizes the significance of the
	log likelihood ratio (classic) or Fisher exact test.
	If using Fisher exact test, choose largest LLR to break ties on
	significance.

	Returns nsites; sets the column scores, best log EV and its LLR.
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
  double *best_log_ev,				/* best E-value */
  double *best_llr				/* LLR of best E-value */
)
{
  int i;
  MOTYPE mtype = model->mtype;			/* type of model */
  int n_nsites; 				/* number of different nsites */
  int nsites;					/* optimal number of sites */
  S_POINT *s_points = NULL;			/* for use with align_top...*/
  BOOLEAN classic = (dataset->objfun==Classic);	// Classic meme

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
  *best_llr = -BIG;
  *best_log_ev = BIG;
  nsites = 0;
  for (i=0; i<n_nsites; i++) {			/* nsites */
    double score = s_points[i].score;		/* -log_pop */
    int N = s_points[i].nsites0;
    double wN = s_points[i].wgt_nsites; 
    double log_ev;
    if (classic) {
      log_ev = get_log_sig(score, model->mtype, w, wN, N, model->invcomp,
        model->pal, dataset);
    } else {
      int rank = model->maxima[N-1].rank;
      int pos = n_maxima;
      int neg = n_neg_maxima;
      int pos_succ = N;
      int neg_succ = rank - N;
      double log_pv = getLogFETPvalue(
        pos_succ, pos, neg_succ, neg,
        1 // skips expensive calculation for p-values > 0.5, just returns 0.
      );
//FIXME
      log_ev = get_log_sig(-log_pv, model->mtype, w, wN, N, model->invcomp,
        model->pal, dataset);
      //fprintf(stdout, "w %d pos_succ %d pos %d neg_succ %d neg %d log_pv %g pv %g LLR %g log_ev %g\n",
     //   w, pos_succ, pos, neg_succ, neg, log_pv, exp(log_pv), score, log_ev);
    }

    RND(log_ev, RNDDIG, log_ev);

    if (TRACE) printf("w %d N %d wN %f log_ev %f \n", w, N, wN, log_ev);

    /* save EV if best so far, breaking ties using LLR */
    if ( 
      (classic && RNDEPS < *best_log_ev - log_ev) ||
      (log_ev < *best_log_ev) ||
      (log_ev == *best_log_ev && score > *best_llr) ) { 
      nsites = N;				/* number of sites */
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
*/
/***********************************************************************/
static void diff_set_pY(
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
  model->ll = E_STEP(model, dataset);		// set z using masked model
  set_pY(model->w, invcomp, pal, dataset, 0);
  get_not_o(dataset, model->w);			// Already set during EM.

  // E_STEP on the control dataset.
  get_not_o(neg_dataset, model->w);		// Not set yet so initialize.
  E_STEP(model, neg_dataset);
  set_pY(model->w, invcomp, pal, neg_dataset, 0);

  // Restore the unmasked span of the original model's theta matrix.
  copy_theta(saved_theta+small_index, model->theta, model->w, alength);

} // diff_set_pY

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
  DATASET *dataset,			/* the dataset */
  int n_maxima	 			/* number of possible sites */
)
{
  int i, w, ini_w, best_w, min_w, max_w, ma_w, ma_off;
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
  // Set the minimum and maximum widths.
  //
  ini_w = best_w = model->w;			/* initial motif width */
  min_w = model->min_w;				/* minimum width */

  //
  // Get the best nsites using the full motif width.
  // 
  int best_nsites = (min_nsites==max_nsites) ? min_nsites :
    get_best_nsites(model, dataset, min_nsites, max_nsites, 
      model->w, n_maxima, 0, model->maxima, col_scores, &log_ev, &llr);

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
    max_w, n_maxima, 0, model->maxima, col_scores, &log_ev, &llr);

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
      best_w, n_maxima, 0, model->maxima, col_scores, &log_ev, &llr);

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
	sort_maxima_by_z

	The maxima are based on the Z array (probability that a position
	is a site.  In order to sort the maxima, we assign their "prob"
	field either Z (classic) or the LLR of the site (otherwise).
*/
/***********************************************************************/
static void sort_maxima_by_z(
  MODEL *model,				/* the model */
  DATASET *dataset,			/* the dataset */
  DATASET *neg_dataset,			/* the contorl dataset */
  int n_maxima	 			/* number of possible sites */
)
{
  int i;
  BOOLEAN invcomp = model->invcomp;     	/* reverse complement strand */

  //
  // Assign the value of Z to the "prob" of each site in the 
  // list of maxima (Classic). Otherwise use the LLR of the site.
  //
  for (i=0; i<n_maxima; i++) {
    int x = model->maxima[i].x;
    BOOLEAN neg = model->maxima[i].negative;
    SAMPLE *s = neg ? neg_dataset->samples[x] : dataset->samples[x];
    double *zi = s->z;				// Zi[j], j in [-lseq...+lseq]
    int y = model->maxima[i].y;
    int j = y + 1;				// Z_i = j
    double z;
    if (dataset->objfun == Classic) {
      z = invcomp ? MIN(1.0,Zi(-j)+Zi(j)) : Zi(j);
    } else {
      // Use the (erased) LLR of sites for sorting maxima.
//FIXME: This should be used for Classic, too.
// It fixes a bug in Oops and Zoops where no site was included when
// a sequence has 2 or more good sites (since Z is then split across the sites).
      // compute LLR of site
      int w = model->w;
      double *lcb = s->logcumback;		/* log cumulative bkg. probability */
      THETA logtheta1 = model->logtheta;	/* motif log(theta) */
      double *not_o = s->not_o;			/* Pr(V_ij = 1) */
      double init = -Log_back(lcb, y, w) + LOG(not_o[y]);
      z = init;
      for (j=0; j<w; j++) z += logtheta1(j, (int) s->res[y+j]);
      // negative strand
      if (invcomp) {
        double z_rc = init;
        THETA logtheta1_rc = model->logtheta_rc;/* motif log(theta) rev. comp. */
        for (j=0; j<w; j++) z_rc += logtheta1_rc(j, (int) s->res[y+j]);
        z = MAX(z, z_rc);
      }
    }
    RND(z, 11, model->maxima[i].prob);
  }

  //
  // Sort the maxima by "prob".
  //
  qsort((char *) model->maxima, n_maxima, sizeof(p_prob), pY_compare);

} // sort_maxima_by_z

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
double discretize(
  MODEL *model,				/* the model */
  DATASET *dataset,			/* the dataset */
  DATASET *neg_dataset,			/* the control dataset */
  double (*E_STEP)(MODEL *, DATASET *)	// E_STEP function
)
{
  int i, j;
  BOOLEAN invcomp = model->invcomp;     	/* reverse complement strand */
  BOOLEAN pal = model->pal;     		/* force DNA palindromes */
  MOTYPE mtype = model->mtype;			/* type of model */
  int w, min_w, max_w, ini_w, ma_w;		/* motif width */
  int min_nsites = model->min_nsites;		/* minimum nsites */
  int max_nsites = model->max_nsites;		/* maximum nsites */
  int n_maxima = 0;	 			/* number of possible sites */
  int n_pos_maxima = 0;	 			/* number of possible sites */
  int n_neg_maxima = 0;	 			/* number of possible sites */
  double log_pv;				/* log p-value of motif */
  double log_ev;				/* log E-value of score */
  double llr;					// LLR of best E-value
  int ma_off=0;					/* multiple alignment offset */
  int best_off;					/* motif offset */
  int nsites=0, best_nsites=0;			/* number of sites */
  double col_scores[MAXSITE];			/* column scores */
  OBJTYPE objfun = dataset->objfun;		// objective function
  BOOLEAN classic = (objfun==Classic);		// Classic meme
  int alength = dataset->alength;		// alphabet length

  /* 
    set minimum and maximum widths
  */
  ini_w = model->w;				/* initial motif width */
  min_w = model->min_w;				/* minimum width */

  /* create space for the maxima from both datasets*/
  n_maxima = (mtype==Tcm) ? ps(dataset, min_w) : dataset->n_samples;
  if (!classic) n_maxima += (mtype==Tcm) ? ps(neg_dataset, min_w) : neg_dataset->n_samples;
  Resize(model->maxima, n_maxima, p_prob);

  /* 
    initialize pY from z for both datasets
  */
  if (classic) {
    set_pY(model->w, invcomp, pal, dataset, 0);
    // Don't include the PSP probabilities in log_not_o (used in get_max())
    // because z already takes them into account.
    get_not_o(dataset, model->w);
  } else if (objfun==Differential) {
    // Initialize pY (and select best motif width).
    diff_set_pY(model, dataset, neg_dataset, E_STEP);
  } else if (objfun==CVDifferential) {
    // FIXME
  } else {
    fprintf(stderr, "Unknown type of objective function.\n");
    exit(1);
  }

  /* 
    get the possible sites (maxima) in both datasets
  */
  n_maxima = n_pos_maxima = get_max(mtype, dataset, FALSE, model->w, model->maxima, invcomp, FALSE);
  if (n_maxima < min_nsites) return nsites; 	// Exit if not enough sites.
  if (!classic) n_maxima += get_max(mtype, neg_dataset, TRUE, model->w, (model->maxima)+n_pos_maxima, invcomp, FALSE);

  /* 
    sort all maxima (in both datasets together) by Z
  */
  sort_maxima_by_z(model, dataset, neg_dataset, n_maxima);

  /*
    set the ranks of the positive maxima and remove the control maxima
  */
  if (!classic) {
    for (i=j=0; i<n_maxima; i++) {
//FIXME
//printf("sorted maxima: i %d prob %g type %s\n", i, model->maxima[i].prob, model->maxima[i].negative ? "neg" : "pos") ;
      if (! model->maxima[i].negative) {
	model->maxima[i].rank = i+1;
	model->maxima[j++] = model->maxima[i];
      }
    }
    n_neg_maxima = n_maxima - n_pos_maxima;
    n_maxima = n_pos_maxima;
  }

#ifdef DEBUG
#ifdef PARALLEL
#undef printf
#endif
  //printf("nmax = %d start %d %d %3.0f %3.0f %s\n", n_maxima, 
  //   model->iseq, model->ioff, model->pw, model->psites, model->cons0);
  //print_theta(1000*model->iseq+model->ioff, 1, model->nsites_dis,
  //  model->theta, model->w, 0, "", dataset, stdout);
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

  //
  // Get best width and nsites for the motif.
  //
  best_off = 0;
  if (classic) {
    best_off = classic_get_width_and_nsites(model, dataset, n_maxima);
  } else if (objfun == Differential) {
    // get the best number of sites using the high-RE span
    best_nsites = (min_nsites==max_nsites) ? min_nsites :
      get_best_nsites(model, dataset, min_nsites, max_nsites, 
	model->w, n_maxima, n_neg_maxima, model->maxima, col_scores, &log_ev, &llr);
    if (best_nsites < min_nsites) return nsites;
    model->nsites_dis = best_nsites;		/* after discretization */
    model->logpv = log_ev;			/* p-value */
    model->logev = log_ev;			/* E-value */
    model->llr = llr;				// LLR of best E-value
  } else if (objfun == CVDifferential) {
    //FIXME
  } else {
    fprintf(stderr, "Unknown type of objective function.\n");
    exit(1);
  }

  // Discretize the sites in Z using the best width, offset and nsites.
  set_z(model, dataset);

  if (TRACE) {
     w = model->w;
     printf( 
     "ini_w %d w %d off %d nsites %d pv %9.2e EV %9.2e cons %*.*s %s\n",
      ini_w, w, best_off, model->nsites_dis, exp(model->logpv), 
      exp(model->logev), w, w, (model->cons0)+best_off, model->cons0);
  }

  return best_nsites; 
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


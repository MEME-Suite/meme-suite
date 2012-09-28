/***********************************************************************
*                                                                      *
* MEME                                                                 *
* Copyright 1994-2012, The Regents of the University of California     *
* Author: Timothy L. Bailey                                            *
*                                                                      *
***********************************************************************/
/* init.c */
/*
  Initialize meme.
*/

#define ABS_MIN_W 2

#include "meme.h"
#include "general.h"
#include "banner.h"
#include "dir.h"
#include <sys/types.h>
#include <unistd.h>
#include "io.h"
#include "psp.h"

#ifndef EXP
#define EXP 0
#else
#define EXP 1
#endif

/* priors */
#define PROTEIN_PLIB "prior30.plib"
#define DNA_PLIB "dna.plib"

#define ROUNDERROR (1E-12)

/* User input parameters */

// NEW MEME Only Stuff:
static char *c_mask_type = NULL;	// input string for mask_type
static char *mask = NULL;		// run from this mask only if given
static int w_key = 0;			// width of keys
static int min_key = 0;			// minimum key width to try 
static int max_key = 0;			// maximum key width to try 
static int dna_min_key = 6;
static int dna_max_key = 7;
static int prot_min_key = 3;
static int prot_max_key = 4;
static int kmer = 0;			// preserve k-mers when shuffling positive dataset
static int dna_kmer = 2;		// default for DNA
static int protein_kmer = 1;		// default for protein
static int n_copies = 0;		// make one shuffled copy of each positive sequence
static int def_n_copies = 1;
static BOOLEAN use_psp = TRUE;		// create PSP from word logp values for NEW MEME
static BOOLEAN use_fet = FALSE;		// use Fisher Exact Test in discretize()
static BOOLEAN no_sites = FALSE;	// don't print sites or block diagrams if TRUe
static double psp_slack = 0;		// scale PSP to range [0.1,0.9]
static double def_psp_slack = 0.2;	// scale PSP to range [0.1,0.9]


// CLASSIC MEME STUFF
static BOOLEAN check_syntax = FALSE;	/* exit after checking syntax if true */
static char *datafile = NULL;		/* positive examples */
static char *sf = NULL;			/* name to print for datafile */
static char *negfile = NULL;		/* negative examples */
static char *obj = "ic";		/* objective function string */
static char *bfile = NULL;		/* use default background Markov model file */
static char *pspfile = NULL;		/* use positional priors */
static BOOLEAN psp2 = FALSE;		/* true if 2-stranded positional priors */
static char *default_output_dirname = "meme_out";	// default name of output
							// directory
static BOOLEAN clobber = FALSE;		/* default is not to overwrite existing files */
static char *plib_name = NULL;		/* use default library */
static char *mod = "zoops";		/* model type input string; default ZOOPS */
static char *alph = "DNA";		// sequence alphabet: IUPAC DNA 1-letter
static BOOLEAN revcomp_given = FALSE;	// -revcomp or -norevcomp given?
static BOOLEAN revcomp;			// whether to use both DNA strands
static int pal = 0;			// = 0, no palindromes
					// = 1, force DNA palindromes,
static BOOLEAN ma_trim = TRUE; 		 /* trim width using multiple alignment method */
static double wg = 11;			/* default gap weight */
static double ws = 1;			/* default space weight */
static BOOLEAN endgaps = TRUE;		/* count end gaps in multiple alignment */
static double distance = 1e-5;		/* squared euclidean distance for convergence */
static char *prior = NULL;		/* prior type input string */
static double beta = -1;		/* scale factor for prior; defaults differ */
static double prob = 1.0;		/* try enough subsequences so P=prob */
static int nmotifs = 1;			/* number of motifs to find */
static char *mfile = NULL;		/* name of known .motifs file*/
static int maxiter = 50;		/* max number iterations of EM on best start */
static double nsites = 0;		/* try one value of nsites0 only if > 0 */
static int min_nsites = 0;		/* minimum nsites0 to try */
static int max_nsites = 0;		/* maximum nsites0 to try */
static double wnsites = 0.8;		/* weight on prior on nsites */
static int w = 0;			/* width of motifs */
static BOOLEAN all_widths=FALSE;	/* all widths between min and max */
static BOOLEAN min_w_set;		/* if set on command line don't override */
static int min_w = 0;			/* minimum W0 to try */
static int max_w = 0;			/* maximum W0 to try */
static MAP_TYPE map_type;		/* type of sequence to theta mapping */
static char *mapname = NULL;		/* map type input string */
static double map_scale=-1;		// scale of sequence to theta mapping:
          				// 	Uni - size of add-n prior (n)
          				// 	Pam - PAM distance (120)
           				// 	Default set in init_em.
static int n_spcons = 0;		// number of specified start points
static char *spcons[MAXG];		/* starting point consensus strings */
static int main_hs = HSIZE;		/* size of heap at "main" w values */
static double hs_decrease =HS_DECREASE;	/* Rate of decrease for heap size */
static BOOLEAN x_branch = FALSE;	/* Use x_branch regardless of seq model */
static BOOLEAN no_x_branch = FALSE;	/* Don't use x_branch, regardless of seq model */
static BOOLEAN w_branch = FALSE;	/* Controls whether width branching occurs */
static BOOLEAN print_heaps = FALSE;	/* Print heaps after branching rounds*/
static BOOLEAN print_pred = FALSE;	// Print out the predicted sites after each
					// round of MEME search (eg subsequence, EM)
static BOOLEAN print_pllr = FALSE;	/* print the LLR of the aligned planted sites*/
static int bfactor = BFACTOR;   	/* branching factor for branching search */
static int maxsize= 0;			/* dataset size limit */
static int seed = 0;			/* random number seed */
static double seqfrac = 1;		/* fraction of input dataset sequences to use */
static char *meme_directory = NULL;	/* meme source directory */
static double max_time = 0;		/* maximum allowed CPU time; ignore if 0 */

/*
  subroutines
*/

/**********************************************************************/
/*
        init_meme

        Set up all the stuff for meme.
*/
/**********************************************************************/
void init_meme(
  int argc,                /* number of input arguments */
  char **argv,             /* input arguments */
  MODEL **model_p,         /* the model */
  MODEL **best_model_p,    /* the best model */
  DATASET **dataset_p,     /* the dataset */
  DATASET **neg_dataset_p, /* dataset of negative examples */
  char *text_filename,     /* name of the text output file */
  char **output_dirname,   /* name of the output directory */
  FILE **text_output       /* destination for text output */
)
{
  int i, j, cc=0, len, pos;
  MOTYPE mtype;			/* type of model */
  PTYPE ptype;			/* type of prior */
  PRIORS *priors;		/* the prior probabilities model */
  P_POINT *p_point;		/* previously learned starting points */
  char *alphabet;		/* alphabet for dataset */
  int alength;			/* length of alphabet */
  MODEL *model=NULL, *best_model=NULL;
  DATASET *dataset=NULL, *neg_dataset=NULL;
  double evt = BIG;   /* no E-value cutoff */
  BOOLEAN no_print = FALSE;     /* turn off printing if parallel and not main */

#ifdef PARALLEL
  /* turn off printing if parallel and not the main processor */
  no_print = (mpMyID() != 0);
#endif

  *output_dirname = default_output_dirname;

  /* get the command line arguments */
  i = 1;
#ifndef lint
  /* print the command line */
  argv[0] = "";
  DO_STANDARD_COMMAND_LINE(1,
    USAGE(USAGE:\n\tmeme\t<dataset> [optional arguments]\n);
    NON_SWITCH(1, <dataset> \t\tfile containing sequences in FASTA format\n,
      switch (i++) {
        case 1: datafile = _OPTION_; break;
        default: COMMAND_LINE_ERROR;
      });
     FLAG_OPTN(1, h, \t\t\tprint this message, USAGE_MESSAGE);
     DATA_OPTN(1, f, ic|dse|ce|le, \tmotif objective function (default: ic), obj = _OPTION_); 
     USAGE(\t\t\t\t"-f ic" is "CLASSIC MEME"; other -f are "NEW MEME");
     DATA_OPTN(1, nmotifs, <nmotifs>, \tmaximum number of motifs to find, nmotifs = atoi(_OPTION_));
     DATA_OPTN(1, neg, <negdataset>, \tfile containing negative sequences, negfile = _OPTION_);
     DATA_OPTN(1, o, <output dir>,
      \tname of directory for output files;\n\t\t\t\twill not replace existing directory,
       *output_dirname = _OPTION_);
     DATA_OPTN(1, oc, <output dir>,
       \tname of directory for output files;\n\t\t\t\twill replace existing directory,
       clobber=TRUE; *output_dirname = _OPTION_);
     FLAG_OPTN(1, text, \t\t\toutput in text format (default: HTML), TEXT_ONLY = TRUE);
     DATA_OPTN(1, p, <np>, \t\tuse parallel version with <np> processors, i=i);
     FLAG_OPTN(1, dna, \t\t\tsequences use DNA alphabet, alph = "DNA");
     FLAG_OPTN(1, protein, \t\tsequences use protein alphabet, alph = "PROTEIN");
     FLAG_OPTN(1, revcomp, \t\tallow sites both on DNA strands, revcomp = revcomp_given = TRUE);
     FLAG_OPTN(1, norevcomp, \t\tallow sites on given DNA (or RNA) strand only, revcomp = FALSE; revcomp_given = TRUE);
     FLAG_OPTN(1, pal, \t\t\tforce palindromes (requires -dna), pal = 1);
     DATA_OPTN(1, w, <w>, \t\tmotif width, w = atoi(_OPTION_));
     DATA_OPTN(1, minw, <minw>, \t\tminimum motif width, min_w = atoi(_OPTION_); min_w_set=TRUE);
     DATA_OPTN(1, maxw, <maxw>, \t\tmaximum motif width, max_w = atoi(_OPTION_));
     DATA_OPTN(1, bfile, <bfile>, \tname of background Markov model file, bfile = _OPTION_);
     DATA_OPTN(1, evt, <ev>, \t\tstop if motif E-value greater than <evt>, evt = atof(_OPTION_));
     DATA_OPTN(1, maxiter, <maxiter>, \tmaximum EM iterations to run, maxiter = atoi(_OPTION_));
     DATA_OPTN(1, distance, <distance>, \tEM convergence criterion, distance = atof(_OPTION_));
     DATA_OPTN(1, wnsites, <wnsites>, \tweight on expected number of sites, wnsites=atof(_OPTION_));
     DATA_OPTN(1, prior, dirichlet|dmix|mega|megap|addone, \ttype of prior to use, prior = _OPTION_);
     DATA_OPTN(1, b, <b>, \t\tstrength of the prior, beta = atof(_OPTION_));
     DATA_OPTN(1, plib, <plib>, \t\tname of Dirichlet prior file, plib_name = _OPTION_);
     DATA_OPTN(1, spfuzz, <spfuzz>, \tfuzziness of sequence to theta mapping, map_scale = atof(_OPTION_));
     DATA_OPTN(1, spmap, uni|pam, \tstarting point seq to theta mapping type, mapname = _OPTION_);
     DATA_OPTN(1, maxsize, <maxsize>, \tmaximum dataset size in characters, maxsize = atoi(_OPTION_));
     DATA_OPTN(1, sf, <sf>, \t\tprint <sf> as name of sequence file, sf = _OPTION_);
     DATA_OPTN(1, time, <t>, \t\tquit before <t> CPU seconds consumed, max_time = atof(_OPTION_));
     FLAG_OPTN(2, check_syntax, \t\tcheck input syntax and exit, check_syntax = TRUE);
     FLAG_OPTN(1, no_sites, \t\tdo not store sites or block diagrams in output, no_sites = TRUE);
     FLAG_OPTN(1, nostatus, \t\tdo not print progress reports to terminal, NO_STATUS = TRUE);
     FLAG_OPTN(1, V, \t\t\tverbose mode, VERBOSE = TRUE);
     USAGE(\t=====================CLASSIC MEME ONLY ============================);
     DATA_OPTN(1, mod, oops|zoops|anr, \tdistribution of motifs, mod = _OPTION_);
     DATA_OPTN(1, nsites, <sites>, \tnumber of sites for each motif, nsites=atof(_OPTION_));
     DATA_OPTN(1, minsites, <minsites>, \tminimum number of sites for each motif, min_nsites=atoi(_OPTION_));
     DATA_OPTN(1, maxsites, <maxsites>, \tmaximum number of sites for each motif, max_nsites=atoi(_OPTION_));
     DATA_OPTN(1, cons, <cons>, \t\tconsensus sequence to start EM from, spcons[n_spcons++] = _OPTION_);
     DATA_OPTN(1, psp, <pspfile>, \tname of positional priors file, pspfile = _OPTION_);
     FLAG_OPTN(1, nomatrim, \t\tdo not adjust motif width using multiple\n\t\t\t\talignment, ma_trim = FALSE);
     DATA_OPTN(1, wg, <wg>, \t\tgap opening cost for multiple alignments, wg=atof(_OPTION_));
     DATA_OPTN(1, ws, <ws>, \t\tgap extension cost for multiple alignments, ws=atof(_OPTION_));
     FLAG_OPTN(1, noendgaps, \t\tdo not count end gaps in multiple alignments, endgaps = FALSE);
     USAGE(\t=====================NEW MEME ONLY ================================);
     DATA_OPTN(1, mask_type, sym|tri, \ttype of mask to use in search for starts (default: sym), c_mask_type = _OPTION_);
     DATA_OPTN(1, k, <k>, \t\tnumber of key positions to use in mask, w_key = atoi(_OPTION_));
     DATA_OPTN(1, mink, <mink>, \t\tminimum number of key positions to use in mask, min_key = atoi(_OPTION_));
     DATA_OPTN(1, maxk, <maxk>, \t\tmaximum number of key positions to use in mask, max_key = atoi(_OPTION_));
     DATA_OPTN(1, mask, <mask>, \t\tuse just the given mask in search for starts, mask = _OPTION_);
     DATA_OPTN(1, kmer, <kmer>, \t\tpreserve <kmer> frequencies when shuffling\n\t\t\t\t(default: dna=2; protein=1), kmer = atoi(_OPTION_));
     DATA_OPTN(1, ncopies, <ncopies>, \tmake <ncopies> shuffled copies of each seq, n_copies = atoi(_OPTION_));
     FLAG_OPTN(1, no_psp, \t\tdo not use psp, use_psp = FALSE);
     DATA_OPTN(1, slack, <slack>, \tscale PSP to range [slack/2:1-slack/2], psp_slack=atof(_OPTION_));
     FLAG_OPTN(1, use_fet, \t\tuse FET in discretization step with -f dse; (default: use MW), use_fet = TRUE);
     //USAGE(\t=====================EXPERIMENTAL=================================);
     DATA_OPTN(EXP, psp2, <pspfile>, \tname of 2-stranded positional priors file\n\t\t\t\t(requires -revcomp), pspfile = _OPTION_;psp2 = TRUE);
     DATA_OPTN(EXP, heapsize, <hs>, \tsize of heaps for widths where substring \n\t\t\t\tsearch occurs, main_hs = atoi(_OPTION_));
     FLAG_OPTN(EXP, x_branch, \t\tperform x-branching, x_branch=TRUE);
     FLAG_OPTN(EXP, no_x_branch, \t\tdo not perform x-branching, no_x_branch=TRUE);
     FLAG_OPTN(EXP, w_branch, \t\tperform width branching, w_branch=TRUE);
     FLAG_OPTN(EXP, allw, \t\t\tinclude all motif widths from min to max, all_widths=TRUE);
     DATA_OPTN(EXP, bfactor, <bf>, \t\tbranching factor for branching search, bfactor = atoi(_OPTION_));
     FLAG_OPTN(EXP, print_pred, \t\tprint out the sites predicted by meme, print_pred = TRUE);
     FLAG_OPTN(EXP, print_heaps, \t\tprint heaps after each branching round, print_heaps = TRUE);
     FLAG_OPTN(EXP, planted_LLR, \t\tprint the LLR of the aligned planted sites, print_pllr = TRUE);
     DATA_OPTN(EXP, mfile, <mfile>, \tfile of known motifs, mfile = _OPTION_);
     DATA_OPTN(EXP, seed, <seed>, \t\tseed for random numbers in sampling, seed = atoi(_OPTION_));
     DATA_OPTN(EXP, seqfrac, <seqfrac>, \tfraction of sequences to use, seqfrac= atof(_OPTION_));
     FLAG_OPTN(EXP, trace, \t\ttrace starting points, TRACE = TRUE);
     FLAG_OPTN(EXP, print_all, \t\tprint all debug information, PRINTALL = TRUE);
     FLAG_OPTN(EXP, print_w, \t\tprint erasure matrix, PRINT_W = TRUE);
     FLAG_OPTN(EXP, print_z, \t\tprint missing information matrix, PRINT_Z = TRUE);
     FLAG_OPTN(EXP, print_ll, \t\tprint log-likelihood during EM, PRINT_LL = TRUE);
     FLAG_OPTN(EXP, print_starts, \t\tprint starting points, PRINT_STARTS = TRUE);
  )
#endif

  /* exit if check_syntax is on */
  if (check_syntax) exit(0);

  /* set random number generator */
  srand48(seed);

  /* get the objective function type */
  OBJTYPE objfun;		/* type of objective function */
  static BOOLEAN meme_classic = FALSE;
  char *objfun_str = NULL;	// descriptive string
  if (!strcmp(obj, "ic") || !strcmp(obj, "ev")) {
    objfun = IC;
    objfun_str = "Significance of Information Content of motif (ic)";
    meme_classic = TRUE;
  } else if (!strcmp(obj, "dse")) {
    objfun = DSE;
    objfun_str = "Discriminative Sequence Enrichment (dse)";
  } else if (!strcmp(obj, "ce")) {
    objfun = CE;
    objfun_str = "Central Enrichment (ce)";
  } else if (!strcmp(obj, "le")) {
    objfun = LE;
    objfun_str = "Local Enrichment (le)";
  } else {
    printf("Unknown objective function type: %s. \n", obj); exit(1);
  }

  // Check for improper use of MEME Classic / NEW MEME arguments
  if (meme_classic) {	// MEME CLASSIC
    char *error_switch = NULL;
    if (c_mask_type != NULL) {
      error_switch = "-mask_type";
    } else if (w_key != 0) {
      error_switch = "-k";
    } else if (min_key != 0) {
      error_switch = "-mink";
    } else if (max_key != 0) {
      error_switch = "-maxk";
    } else if (mask != NULL) {
      error_switch = "-mask";
    } else if (kmer != 0) {
      error_switch = "-kmer";
    } else if (n_copies != 0) {
      error_switch = "-ncopies";
    } else if (use_psp == FALSE) {
      error_switch = "-no_psp";
    } else if (psp_slack != 0) {
      error_switch = "-slack";
    } else if (use_fet == TRUE) {
      error_switch = "-use_fet";
    }
    if (error_switch != NULL) {
      fprintf(stderr, "You cannot use %s with CLASSIC MEME.\n", error_switch); 
      exit(1);
    }
  } else {		// NEW MEME
    char *error_switch = NULL;
    if (strcmp(mod, "zoops")) {		// only zoops allowed in NEW MEME
      error_switch = "-mod";
    } else if (nsites != 0) {
      error_switch = "-nsites";
    } else if (min_nsites != 0) {
      error_switch = "-minsites";
    } else if (max_nsites != 0) {
      error_switch = "-maxsites";
    } else if (n_spcons > 0) {
      error_switch = "-cons";
    } else if (pspfile != NULL) {
      error_switch = "-psp";
    } else if (ma_trim != TRUE) {
      error_switch = "-nomatrim";
    } else if (wg != 11) {
      error_switch = "-wg";
    } else if (ws != 1) {
      error_switch = "-ws";
    } else if (endgaps != TRUE) {
      error_switch = "-noendgaps";
    }
    if (error_switch != NULL) {
      fprintf(stderr, "You can only use %s with CLASSIC MEME (-f ic).\n", error_switch); 
      exit(1);
    }
  }

  if (!meme_classic) {
    ma_trim = FALSE;		// not supported for NEW MEME
    // set psp defaults
    if (psp_slack == 0) psp_slack = def_psp_slack;
  }

  /* get the model type */
  if (meme_classic) {
    if (!strcmp(mod, "anr") || !strcmp(mod, "tcm")) {
      mtype = Tcm;
      if (pspfile) { /* PM FIXME */
	fprintf (stderr, "-mod anr (-mod tcm) not yet supported for with -psp.\n"); exit(1);
      }
    } else if (!strcmp(mod, "oops")) {
      mtype = Oops;
    } else if (!strcmp(mod, "zoops")) {
      mtype = Zoops;
    } else {
      mtype = Zoops;        /* prevent warning */
      fprintf(stderr, "Unknown model type: %s. \n", mod); exit(1);
    }
  } else {
    mtype = Zoops;
  }

  //
  // Process arguments common to CLASSIC MEME and NEW MEME
  //

  if (nmotifs >= MAXG) {
    fprintf(stderr, "-nmotifs larger than MAXG-1.  Use smaller -nmotifs or recompile with larger MAXG.\n"); 
    exit(1);
  }

  /* get the name of the directory where MEME is installed */
  if (!meme_directory) {      /* not given on command line */
    meme_directory = MEME_DIR;
  }

  /* check seqfrac */
  if (seqfrac > 1 || seqfrac <=0) {
    fprintf(stderr, "seqfrac must be in (0, 1]\n"); exit(1);
  }

  // Check the alphabet and set up default mappings and priors.
  if (!strcmp(alph, "DNA")) {		// DNA
    alphabet = DNA0;
    if (!mapname) mapname = "uni";    	// uniform prior mapping
    if (!prior) prior = "dirichlet";    // simple dirichlet prior
    if (!revcomp_given) revcomp = TRUE;	// scan both strands
  } else {          			// PROTEIN
    alphabet = PROTEIN0;
    if (!mapname) mapname = "pam";	// PAM mapping
    if (!prior) {
      switch (mtype) {
	case Oops:
	  prior = "dmix";
		break;
	case Zoops:
	case Tcm:
	  prior = "megap";
		break;
	default:
	  prior = "dirichlet"; break;
      }
    }
    if (revcomp_given) {
      fprintf(stderr, "You cannot use -revcomp or -norevcomp with -protein.\n"); exit(1);
    } else {
      revcomp = FALSE;			// for completeness
    }
  } /* set alphabet and priors defaults */

  /* find out type of prior */
  if (!strcmp(prior, "dirichlet")) {
    ptype = Dirichlet;
    if (beta < 0) beta = 0.01;      /* default b = 0.01 */
  } else if (!strcmp(prior, "dmix")) {
    ptype = Dmix;
    if (beta < 0) beta = 0;     /* default b = 0 for dmix */
  } else if (!strcmp(prior, "megadmix") || !strcmp(prior, "mega")) {
    ptype = Mega;       /* use mega prior heuristic */
  } else if (!strcmp(prior, "megap")) {
    ptype = MegaP;        /* discretization uses b=0 */
  } else if (!strcmp(prior, "addone")) {
    ptype = Addone;
  } else {
    ptype = Dirichlet;        /* prevent warning */
    fprintf(stderr, "Unknown type of prior: %s!\n", prior); exit(1);
  }

  /* convert the alphabet to upper case */
  for (i=0; alphabet && (cc = alphabet[i]); i++)
    if (islower(cc)) alphabet[i] = toupper(cc);

  /* setup hashing function for encoding strings as integers */
  alength = setup_hash_alph(alphabet);

  /* read the samples and set up globals */
  dataset = read_seq_file(datafile, alphabet, revcomp, seqfrac);
  if (!dataset) exit(1);

  // Set stuff in the dataset.
  dataset->meme_classic = meme_classic;
  dataset->use_psp = use_psp;
  dataset->use_fet_in_discretize = use_fet;
  dataset->no_sites = no_sites;
  dataset->dna = !strcmp(alph, "DNA");
  dataset->invcomp = revcomp;
  dataset->objfun = objfun;
  dataset->objfun_str = objfun_str;
  dataset->psp_slack = psp_slack;		// used in new_starts

  // Set width if mask given.
  if (mask) {
    w = strlen(mask);
    min_w = max_w = w;
    // Check that any given mask is legal.
    char *allowed = "Xx.";
    if (strspn(mask, allowed) != w) {
      die("Illegal character(s) in mask (%s).  Only '%s' allowed.\n", mask, allowed);
    }
  } // mask

  // read in psp file if one given
  if (pspfile) {
    read_psp_file(pspfile, dataset, psp2, revcomp, mtype);
    // warn that we are using the W in the PSP file as minw 
    if (!min_w_set) {
      fprintf(stderr,"Setting minimum motif width to width of the prior in the PSP file: %d\n",
	dataset->psp_w);
      min_w = dataset->psp_w;
    }
  } else { 			/* no PSP file */
    dataset->psp_w = min_w;
  }

  /* initialize the background model */
  init_meme_background(bfile, revcomp, dataset);

  /* reset the current alphabet since it may be clobbered by the above */
  (void) setup_hash_alph(alphabet);

  /* prevent too long jobs */
  if (maxsize != 0) {
    maxsize = meme_classic ? 1e5 : 1e8;
    if (dataset->total_res > maxsize) {
      fprintf(stderr, "Dataset too large (> %d).  Rerun with larger -maxsize.\n",
	maxsize);
      exit(1);
    }
  }

  /* Calculate optimal split points for this dataset; no-op if non-parallel */
  balance_loop(dataset->samples, dataset->n_samples);

  /* read in known motifs file */
  if (mfile) {
    FILE *fdata;
    if ((fdata = fopen(datafile, "r")) == NULL) {
      die("Error opening known motifs file: %s\n", datafile);
    }
    dataset->nkmotifs = read_motifs(fdata, mfile, dataset->motifs, FALSE, NULL);
    nmotifs = dataset->nkmotifs;
    prob = 0;				/* don't sample starts */
    dataset->pal = 0;			/* no palindrome testing */
  } else {
    dataset->nkmotifs = 0;
  }

  /* create the priors */
  if (ptype == Dmix || ptype == Mega || ptype == MegaP) {
    /* make the name of the prior library */
    if (!plib_name) {
      char *tmp1, *tmp2;
      if (!strcmp(alphabet, PROTEIN0)) {
        plib_name = PROTEIN_PLIB; /* default mixture prior for proteins */
      } else {
        plib_name = DNA_PLIB;   /* default mixture prior for DNA */
      }
      /* prepend meme_directory to file name */
      Strcat(tmp1, meme_directory, "/etc/");
      Strcat(tmp2, tmp1, plib_name);
      plib_name = tmp2;
    }
  }
  if ((ptype == Mega || ptype == MegaP) && beta == -1) {
    /* tlb 5-9-97; wgt_total_res */
    /*beta = 10.0 * dataset->wgt_total_res;*/ /* size of mega prior */
    beta = 5.0 * dataset->wgt_total_res;  /* size of mega prior */
  }
  priors = create_priors(ptype, beta, dataset, plib_name);

  /* check that alphabet in mixture prior matches alphabet */
  if (ptype == Dmix || ptype == Mega || ptype == MegaP) {
    if (strcmp(alphabet,  priors->plib->alphabet)) {
      fprintf(stderr, "The alphabet in the mixture prior file (%s) doesn't match the sequence alphabet.\n", plib_name);
      fprintf(stderr, "prior alphabet   : %s\n", priors->plib->alphabet);
      fprintf(stderr, "sequence alphabet: %s\n", alphabet);
      exit(1);
    }
  }

  /* set number of occurrences of sites */
  if (nsites != 0) {
    if (mtype == Oops) {
      fprintf(stderr, "You may not specify -nsites with -mod oops\n"); exit(1);
    } 
    min_nsites = max_nsites = nsites;
  }

  /* set search range for nsites */
  if (mtype == Oops) {
    min_nsites = max_nsites = dataset->n_samples;
  } else if (mtype == Zoops) {
    if (min_nsites > dataset->n_samples) {
      fprintf(stderr, "Minimum number of sites too large.  Setting to 2.\n");
      min_nsites = 2;
    }
    if (!min_nsites) min_nsites = 2;      /* default */
    if (max_nsites > dataset->n_samples) {
      fprintf(stderr, "Maximum number of sites exceeded.  Setting to %d.\n",
        dataset->n_samples);
      max_nsites = dataset->n_samples;
    }
    if (!max_nsites) max_nsites = dataset->n_samples; /* default */
  } else {            /* TCM model */
    if (min_nsites<2) min_nsites = 2;     /* default */
    if (!max_nsites) max_nsites = MIN(5*dataset->n_samples, 50);
  }

  /* check that max number of sites >= min number of sites */
  if (min_nsites > max_nsites) {
    fprintf(
      stderr, 
      "The minimum number of sites is set to %d. "
      "It should be less than the max number of sites (%d).\n",
      min_nsites,
      max_nsites
    );
    exit(1);
  }
  /* check that there are enough possible sites */
  if (min_nsites < 2) {
    fprintf(stderr, "You must specify a minimum of 2 or more sites.\n");
    exit(1);
  }
  if (max_nsites < 2) {
    fprintf(stderr, "It must be possible for at least 2 sites to fit.\n");
    exit(1);
  }

  /* check weight on prior on nsites */
  if (wnsites >= 1 || wnsites < 0) {
    fprintf(stderr, "<wnsites> must be in range [0..1).\n"); exit(1);
  }

  /* check that no sequence too short */
  if (dataset->min_slength < MIN_W) {
    fprintf(stderr,
     "All sequences must be at least %d characters long.  Remove ",
        MIN_W);
    fprintf(stderr, "shorter sequences\nand rerun.\n");
    exit(1);
  }

  /* set up globals */
  if (w) {			/* w specified; set min_w and max_w */
    max_w = min_w = w;
    //fprintf(stderr,"w set, setting max and min to %d#######\n",w);
  }
  if (meme_classic) {
    if (!min_w) min_w = MIN_W;
    if (!max_w) max_w = MAX_W;
  } else {
    // NEW MEME defaults for min_w and max_w.
    if (!min_w) min_w = 6;
    if (!max_w) max_w = 20;
  }

  /* oops model: limit max_w to shortest seq */
  if (mtype == Oops && max_w > dataset->min_slength) {
    max_w = dataset->min_slength;
    fprintf(stderr,
      "maxw > length of shortest sequence (%ld).", dataset->min_slength);
    fprintf(stderr, "  Setting maxw to %d.\n", max_w);
  }

  /* all models: limit max_w to longest seq */
  if (max_w > dataset->max_slength) {
    max_w = dataset->max_slength;
    fprintf(stderr, "maxw > length of longest sequence (%ld).", dataset->max_slength);
    fprintf(stderr, "  Setting maxw to %d.\n", max_w);
  }
  if (max_w > MAXSITE) {
    fprintf(stderr, "maxw too large (> %d).  Recompile with larger MAXSITE.\n", MAXSITE); exit(1);
  }
  if (max_w > dataset->min_slength) {		// don't allow larger than minimum sequence length
    max_w = MIN(MAXSITE, dataset->min_slength);
  }

  /* check that min_w <= max_w */
  if (min_w > max_w) {
    if (pspfile) {
      fprintf(stderr, "PSP file w = %d > maxw = %d. Respecify larger -maxw.\n", dataset->psp_w, max_w);
      exit(1);
    }
    fprintf(stderr, "minw > maxw.  Setting minw to %d.\n", max_w);
    min_w = max_w;
  }

  /* check that min_w and max_w are at least ABS_MIN_W */
  if (min_w < ABS_MIN_W) {
    fprintf(stderr, "Minimum width (%d) must be >= %d.  Respecify larger -w or -minw.\n", min_w, ABS_MIN_W); exit(1);
  } else if (max_w < ABS_MIN_W) {
    fprintf(stderr, "Maximum width must be >= %d.  Respecify larger -w or -maxw.\n", ABS_MIN_W); exit(1);
  }

  /* must use TCM if only one sequence */
  if (mtype != Tcm && dataset->n_samples==1) {
    fprintf(stderr, "You must specify '-mod anr' since your dataset contains only one sequence.\n");
    fprintf(stderr, "Alternatively, you might wish to break your sequence into several sequences.\n");
    exit(1);
  }

  /* check that using right alphabet if model type requires it */
  if (strcmp(alph, "DNA")) {
    if (revcomp) {
      fprintf(stderr, "You must use default DNA alphabet if using complementary strand!\n"); exit(1);
    }
    if (pal) {
      fprintf(stderr, "You must use default DNA alphabet if using -pal !\n"); exit(1);
    }
  }

  /* flag search for palindromes */
  dataset->pal = pal;

  /* get the type of mapping between sequences and thetas */
  if (!strcmp(mapname, "uni")) {
    map_type = Uni;
    if (map_scale == -1) map_scale = .5;    /* default add .5 */
  } else if (!strcmp(mapname, "pam")) {
    map_type = Pam;
    if (map_scale == -1) map_scale = 120;   /* default PAM 120 */
  } else {
    fprintf(stderr, "Unknown mapping type: %s. \n", mapname);
    exit(1);
  }

  /* check that IUPAC alphabet if using PAM mapping */
  // mapname == "pam" && alphabet != PROTEIN0
  if (!strcmp(mapname,"pam") && (strcmp(alphabet,PROTEIN0))) {
    fprintf(stderr,
     "Setting sequence to theta mapping type to `Uni' since alphabet not IUPAC.\n");
    mapname = "uni";
  }

  /* set up the sequence to theta mapping matrix for starts */
  dataset->map = init_map(map_type, map_scale, alength, dataset->back, FALSE);
  dataset->lomap = init_map(map_type, map_scale, alength, dataset->back, TRUE);

  /* set up p_point: previously learned components start points */
  p_point = (P_POINT *) mymalloc(sizeof(P_POINT));
  p_point->c = n_spcons;    /* number of specified starts */
  /* the default starting points */
  for (i=0; i<MAXG; i++) {
    p_point->e_cons0[i] = NULL;
    p_point->w[i] = max_w;
    p_point->nsites[i] = nsites;
  }

  /* setup user-specified start points */
  for (i=0; i<n_spcons; i++) {
    char *e_cons = (char *) mymalloc(MAXSITE);    /* encoded version */
    if (i >= MAXG) {
      fprintf(stderr, "Too many starting points.  Increase MAXG and recompile.");
      exit(1);
    }
    p_point->e_cons0[i] = e_cons;
    /* convert the consensus sequence to upper case and encode as integer */
    for (j=0; (cc = spcons[i][j]) != 0; j++) {
      char uc = (islower(cc) ? toupper(cc) : cc);
      e_cons[j] = (uc == 'X') ? alength : hash(uc);
      if (e_cons[j] > alength) {
	fprintf(stderr, "Illegal letter %c in consensus string!\n", cc);
	exit(1);
      }
    }
    /* set width to length of consensus unless -w specified */
    if (w == 0) p_point->w[i] = j;
    /* pad out the consensus sequence with A's */
    for ( ; j < MAXSITE; j++) e_cons[j] = 0;
  }

  // Setup heap size for storage of starting points:
  if (main_hs < 1) {
    fprintf(stderr, "Heap size must be >= 1.\n");
    exit(1);
  } else {
    dataset->main_hs = main_hs;
    dataset->hs_decrease = hs_decrease;
  }

  // Setup a struct recording the desired parameters for branching search:
  BRANCH_PARAMS *branch_params = NULL;
  branch_params = mymalloc(sizeof(BRANCH_PARAMS));

  // Setup branching factor for branching search:
  if (bfactor < 1) {
    fprintf(stderr, "bfactor must be >= 1.\n");
    exit(1);
  } else {
    branch_params->bfactor = bfactor;
  }

  // Record whether the user wants w-branching carried out:
  branch_params->w_branch = w_branch;

  // Record whether the user wants x-branching carried out:
  if (x_branch){
    branch_params->point_branch = X_ONLY;
  } else { 
    branch_params->point_branch = NO_POINT_B;
  }

  // OBSOLETE?
  if (FALSE) {
    // FIXME: This code can be used to set branching as the default 
    // for different alphabets/sequence models using the -x_branch
    // and -no_x_branch switches. Currently the default is set to
    // no branching (in previous if statement).
    /* Record whether the user wants x_branching carried out. The result
       is recorded in the "point_branch" attribute of branch_params. Note
       that the user is only able to specify x_branching or no x_branching.
       This is because we found ACGT (ie regular) branching to be of little
       benefit. */
    if (x_branch) {
      // User has specified they want x-branching... 
      if (no_x_branch) {
	// Invalid to specify x_branch and no_branch simultaneously:
	fprintf(stderr, "x_branch and no_branch cannot be specified"\
			"at the same time");
	exit(1);
      }
      else {
	branch_params->point_branch = X_ONLY;
      }
    } else if (no_x_branch) {
      branch_params->point_branch = NO_POINT_B;
    } else {
      // User did not specify x_branching => Decide based on sequence model:
      // NOTE: branching is the default for oops for DNA only
      if (mtype == Oops && !strcmp(alph, "DNA")) {
	branch_params->point_branch = X_ONLY; // Only x_branch under oops by default.
      } else {
	branch_params->point_branch = NO_POINT_B; // Only x_branch under oops by default.
      }
    } // Deciding branch_params->x_branch
  } // end if 

  // Store the branching parameters for future reference:
  dataset->branch_params = branch_params;

  // Print sites predicted by MEME:
  dataset->print_pred = print_pred;

  // Record whether heaps are to be printed:
  dataset->print_heaps = print_heaps;

  // Record whether llr is to be printed for the alignment of planted sites:
  if (print_pllr) {
    if (w <= 0) {
      fprintf(stderr,
              "Not valid to request llr of planted sites unless length of sites"
              " has been specified.\n");
      exit(1);
    }
  }
  dataset->print_pllr = print_pllr;

  /* make sure nmotifs is as large as the number of starting points */
  if (nmotifs < n_spcons) {
    nmotifs = n_spcons;
    fprintf(stderr, "Setting nmotifs to %d\n", nmotifs);
  }

  /* create the model */
  model = create_model(mtype, revcomp, max_w, alength);
  best_model = create_model(mtype, revcomp, max_w, alength);

  /* initialize log and exp lookup tables */
  init_log();
  init_exp();

  if (!meme_classic) { 				// NEW MEME ONLY
    // Set mask key width defaults.
    if (w_key) max_key = min_key = w_key;
    if (!strcmp(alph, "DNA")) {	// DNA
      if (!min_key) min_key = dna_min_key;
      if (!max_key) max_key = dna_max_key;
    } else {			// protein
      if (!min_key) min_key = prot_min_key;
      if (!max_key) max_key = prot_max_key;
    }
    if (min_key > max_key) min_key = max_key;
    // Set the type of mask.
    if (!c_mask_type) c_mask_type = "sym";	// Default is symmetrical.
    if (strcmp(c_mask_type, "sym") == 0) {
      dataset->mask_type = Sym;
      dataset->mask_type_str = "Symmetrical (sym)";
    } else if (strcmp(c_mask_type, "tri") == 0) {
      dataset->mask_type = Tri;
      dataset->mask_type_str = "Spaced Triples (tri)";
    } else {
      die("Unknown mask type: %s\n", c_mask_type);
    }
    //   1) Create the list of masks, which only needs to be done once.
    //   2) Create the sequence length histogram for the positive sequences
    dataset->masks = create_mask_list(mask, dataset->mask_type, min_w, max_w, min_key, max_key, revcomp);
    dataset->seq_len_hist = create_seq_length_hist(dataset);
    // Not used: mctype
    dataset->mctype = Minp;			// Default: start is word with minimum p-value

    // Set the default kmer size to preserve if shuffling sequences.
    if (kmer == 0) {
      if (!strcmp(alph, "DNA")) {
	kmer = dna_kmer;
      } else {
	kmer = protein_kmer;
      }
    }


    /* create the negative dataset and negative model if negative file given */
    dataset->negfile = negfile;
    if (negfile && objfun != DSE && objfun != DLE) {
      fprintf(stderr, "You can't use -neg with the '%s' objective function.\n", objfun_str); exit(1);
    }
    if (negfile) {
      neg_dataset = read_seq_file(negfile, alphabet, revcomp, 1);
    } else if (objfun == DSE || objfun == DLE) {
      // Set number of shuffled copies for DSE if not given by user.
      if (n_copies == 0) n_copies = def_n_copies;
      // Create negative dataset by shuffling positive dataset preserving kmer frequencies.
      if (kmer < 1) {
        fprintf(stderr, "Illegal value of -kmer (%d).\n", kmer); exit(1);
      }
      if (!NO_STATUS) fprintf(stderr, "Creating negative dataset (kmer=%d, ncopies=%d)...\n", kmer, n_copies);
      neg_dataset = create_shuffled_dataset(dataset, kmer, n_copies, seed);
      if (!NO_STATUS) fprintf(stderr, "Done creating negative dataset...\n");
      dataset->kmer = kmer;
      dataset->ncopies = n_copies;
    }

    if (neg_dataset) {
      //init_meme_background(bfile, revcomp, neg_dataset);
      neg_dataset->dna = dataset->dna;
      neg_dataset->map = dataset->map;
      neg_dataset->lomap = dataset->lomap;
      neg_dataset->priors = priors;
      neg_dataset->wnsites = wnsites;
      neg_dataset->distance = distance;
      neg_dataset->objfun = objfun;
      neg_dataset->meme_classic = FALSE;
    } // negative dataset

    // -use_fet only allowed with DSE
    if (use_fet && objfun != DSE) {
      fprintf(stderr, "You can only use -use_fet with -f dse.\n"); 
      exit(1);
    }

  } // NEW MEME ONLY

  // Check sequence lengths are OK.
  check_sequence_length_distribution(dataset, neg_dataset);

  // CLASSIC MEME: Initialize the probability tables for the objective function.
  if (meme_classic) {
    /* Get for 2 and up because weighting may cause < min_nsites sites */
    init_llr_pv_tables(2, max_nsites, alength, dataset->back, dataset->pal);
  }

  /* set up scratch models */
  model->pal = pal;
  model->min_w = min_w;
  model->max_w = max_w;
  model->all_widths = all_widths;
  model->min_nsites = min_nsites;
  model->max_nsites = max_nsites;
  copy_model(model, best_model, alength);

  /* put meme parameters in dataset */
  dataset->min_w = min_w;
  dataset->max_w = max_w;
  dataset->min_key = min_key;
  dataset->max_key = max_key;
  dataset->use_llr = 0;
  dataset->priors = priors;
  dataset->p_point = p_point;
  dataset->wg = wg;
  dataset->ws = ws;
  dataset->endgaps = endgaps;
  dataset->wnsites = wnsites;
  dataset->ma_adj = ma_trim;
  dataset->distance = distance;
  dataset->prob = prob;
  dataset->nmotifs = nmotifs;
  dataset->maxiter = maxiter;
  dataset->evt = evt;
  dataset->mod = mod;
  dataset->mapname = mapname;
  dataset->map_scale = map_scale;
  dataset->priorname = prior;
  dataset->beta = beta;
  dataset->seed = seed;
  dataset->seqfrac = seqfrac;
  /* save name of prior library */
  if (plib_name) {
    dataset->plib_name = plib_name + strlen(plib_name);
    while (*dataset->plib_name != '/') dataset->plib_name--;
    dataset->plib_name++; /* strip off directory */
  } else {
    dataset->plib_name = NULL;
  }
  dataset->datafile = sf ? sf : datafile; /* name to print */
  dataset->negfile = negfile;
  dataset->bfile = bfile;
  dataset->max_time = max_time;

  /* save command line */
  dataset->command = NULL;
  argv[0] = "meme";
  /*for (i=pos=len=0; i<argc-2; i++) {*/  /* don't save last arguments */
  /* save all arguments; used to not save last 2; why??? */
  for (i=pos=len=0; i<argc; i++) {
    len += strlen(argv[i])+1;     /* +1 for space following */
    Resize(dataset->command, len+2, char);  /* +1 for null */
    strcpy((dataset->command)+pos, argv[i]);
    dataset->command[len-1] = ' ';
    dataset->command[len] = '\0';
    pos = len;
  }
  if (TEXT_ONLY) {
    dataset->output_directory = NULL;
  } else {
    dataset->output_directory = *output_dirname;
  }

  if (TEXT_ONLY == TRUE) {
    // Legacy: plain text output to standard out.
    *text_output = stdout;
  } else {
    if (!no_print) {
      // allow clobbering of the default output directory
      if (*output_dirname == default_output_dirname) { 
	clobber = TRUE;
      } 
      // Failed to create output directory?
      if (create_output_directory(*output_dirname, clobber, !NO_STATUS)) exit(1);
      // Create the name of the text output file 
      // "<dir>/text_filename/" and open it for writing
      char *path = make_path_to_file(*output_dirname, text_filename);
      if ((*text_output = fopen(path, "w")) == NULL) {
        die("Error opening text output file: %s\n", path);
      }
      myfree(path);
    } else {
      *text_output = fopen("/dev/null", "w");		// For when DEBUG_PARALLEL is on
    }
  }

  /* set all the print flags appropriately */
  if (PRINTALL) {
    PRINT_W = TRUE;
    PRINT_Z = TRUE;
    PRINT_LL = TRUE;
    PRINT_STARTS = TRUE;
  }

  /* set up return values */
  *model_p = model;
  *best_model_p = best_model;
  *dataset_p = dataset;
  *neg_dataset_p = neg_dataset;

  /* announce meme */
  banner("MEME", *text_output);
  fprintf(*text_output, "\n\n");
  if (!NO_STATUS) {
    if (meme_classic) {
      fprintf(stderr, "\nCLASSIC MEME on %s sequences\n\n", alph);
    } else {
      fprintf(stderr, "\nNEW MEME %s on %s sequences\n\n", objfun_str, alph);
    }
  }

} /* init_meme */

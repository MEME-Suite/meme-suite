/************************************************************************
*								       	*
*	MEME							       	*
*	Author: Timothy L. Bailey				       	*
*									*
*	Copyright							*
*	(1994 - 2012) The Regents of the University of California.	*
*	All Rights Reserved.						*
*									*
*	Permission to use, copy, modify, and distribute any part of 	*
*	this software for educational, research and non-profit purposes,*
*	without fee, and without a written agreement is hereby granted, *
*	provided that the above copyright notice, this paragraph and 	*
*	the following three paragraphs appear in all copies.		*
*									*
*	Those desiring to incorporate this software into commercial 	*
*	products or use for commercial purposes should contact the 	*
*	Technology Transfer Office, University of California, San Diego,*
*	9500 Gilman Drive, La Jolla, California, 92093-0910, 		*
*	Ph: (619) 534 5815.						*
*									*
*	IN NO EVENT SHALL THE UNIVERSITY OF CALIFORNIA BE LIABLE TO 	*
*	ANY PARTY FOR DIRECT, INDIRECT, SPECIAL, INCIDENTAL, OR 	*
*	CONSEQUENTIAL DAMAGES, INCLUDING LOST PROFITS, ARISING OUT OF 	*
*	THE USE OF THIS SOFTWARE, EVEN IF THE UNIVERSITY OF CALIFORNIA 	*
*	HAS BEEN ADVISED OF THE POSSIBILITY OF SUCH DAMAGE. 		*
*									*
*	THE SOFTWARE PROVIDED HEREUNDER IS ON AN "AS IS" BASIS, AND THE *
*	UNIVERSITY OF CALIFORNIA HAS NO OBLIGATIONS TO PROVIDE 		*
*	MAINTENANCE, SUPPORT, UPDATES, ENHANCEMENTS, OR MODIFICATIONS.  *
*	THE UNIVERSITY OF CALIFORNIA MAKES NO REPRESENTATIONS AND 	*
*	EXTENDS NO WARRANTIES OF ANY KIND, EITHER EXPRESSED OR IMPLIED, *
*	INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF 	*
*	MERCHANTABILITY OR FITNESS FOR A PARTICULAR PURPOSE, OR THAT 	*
*	THE USE OF THE MATERIAL WILL NOT INFRINGE ANY PATENT, 		*
*	TRADEMARK OR OTHER RIGHTS.  					*
*								       	*
************************************************************************/

/* 10-3-99 tlb; replace nrdb with back */
/* 7-29-99 tlb; set model->pal correctly in init_model */
/* 7-02-99 tlb; in erase normalize z_ij to 1.0 so erasing will be complete */
/* 7-02-99 tlb; in erase run just e_step of em */
/* 6-28-99 tlb; remove sigma from model */
/* 8-7-97 tlb; removed Mcm stuff from erase */

/*
	meme <datafile> [options]

	Reads in a sequence file (Pearson/FASTA format).
	Runs EM algorithm with selected values of W and lambda.

	<datafile>	set of samples: [>id sequence]+
*/


#define DEFINE_GLOBALS
#include "dir.h"
#include "meme.h"
#include "calculate_p_y.h"
#include "seed_diffs.h"
#include "sp_matrix.h"
#include "utils.h"
#include "xml-util.h"
#include "display_globals.h"

#ifndef PARALLEL
#define mpMyID() 0
#endif

/* external subroutines */
extern double sqrt(double x);

BOOLEAN no_print = FALSE;	/* turn off printing if parallel and not main */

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
  int i, imotif;
  DATASET *dataset;		/* the dataset */
  DATASET *neg_dataset;		/* the dataset of negative examples */
  MODEL *model;			/* the model */
  MODEL *best_model;		/* the best model found (so far) */
  MOTIF_SUMMARY *motif_summaries = NULL; /* properties of final motifs */
  int n_starts = 0;		/* number of starting points or masks */
  int nmotifs;			/* number of to find */
  double stop_time=0, m1time=0;	/* time when stopped, for motif 1 (secs) */
  char * mask = NULL;		// mask for starting points (NEW MEME)
  char * text_filename = "meme.txt";
  char * xml_filename = "meme.xml";
  char * stylesheet_filename = "meme-to-html.xsl";
  char * helpimg_filename = "help.gif";
  char * html_filename = "meme.html";
  FILE * text_output = NULL; /* File for text output */
  FILE * stderr_sav = NULL;

#ifdef PARALLEL
  int start_start, incr;
  /* Initialize MPI. */
  mpInit(&argc, &argv);
  /* turn off printing if parallel and not the main processor */
  no_print = (mpMyID() != 0);
  incr = mpNodes();
#ifdef DEBUG_PARALLEL
  fprintf(stderr, "Running on %d nodes...\n", incr);
#endif 
#endif /* PARALLEL */

#ifdef debug_ieee
  ieee_handler_setup("common");
#endif

  (void) myclock();		/* record CPU time */

  /* initialize everything from the command line */
  char *output_dirname = NULL;
  init_meme(
    argc, argv, &model, &best_model,
    &dataset, &neg_dataset, text_filename, &output_dirname, &text_output
  );

#ifdef DEBUG_PARALLEL
  // put stderr in separate files for each node: node_#.stderr.txt
  char *err_file_name = NULL;
  if (!TEXT_ONLY) {
    Resize(err_file_name, strlen(output_dirname) + 100, char);
    sprintf(err_file_name, "%s/node_%d.stderr.txt", output_dirname, mpMyID());
  } else {
    Resize(err_file_name, 100, char);
    sprintf(err_file_name, "node_%d.stderr.txt", mpMyID());
  }
  stderr_sav = stderr;
  stderr = fopen(err_file_name, "w");
  myfree(err_file_name);
#endif 

  // Print the command line and dataset information.
  if (!no_print) 
    print_command_line_and_input_summary(argc, argv, text_output, dataset, model);

  // Determine if this is MEME CLASSIC or NEW MEME.
  BOOLEAN meme_classic = dataset->objfun == IC;

  //
  // Find a motif and erase it loop:
  //
  nmotifs = dataset->nmotifs;		/* number of motifs to find */
  if (!no_print && TEXT_ONLY==FALSE) {
    // Resize(motif_summaries, nmotifs, MOTIF_SUMMARY);
    // Use calloc so that all pointers in summaries are NULL.
    motif_summaries = calloc((size_t)nmotifs, sizeof(MOTIF_SUMMARY));
  }

  for (imotif=1; imotif<=nmotifs; imotif++) {

    S_POINT *s_points = NULL;		/* array of starting points */
    int iter = 0;                       /* total number of EM iterations */
    set_n_mult_tests(0);		// keep track of all tests for this motif

    // 29-05-06: Also print motif number if printing of sites is requested:
    if (!NO_STATUS) {
      fprintf(stderr, "\nmotif=%d\n", imotif);
    }

    if (dataset->print_pred) {
      dataset->imotif = imotif;
    }

    /* known motif has been given */
    if (dataset->nkmotifs > 0) {
      model->min_w = model->max_w = dataset->motifs[imotif-1].width;
      model->min_nsites = model->max_nsites = dataset->motifs[imotif-1].pos;
    }

    /* MEME CLASIC: set up the array of starting points for EM */
    if (meme_classic) {
      char *e_cons = dataset->p_point->e_cons0[imotif-1];	/* consensus sequence */
      s_points = get_starts(dataset, model, e_cons, &n_starts);
      if (n_starts == 0) break; 	/* leave loop if no starts found */
    } else {
      // NEW MEME: get the number of masks
      n_starts = get_num_strings(dataset->masks);
    }

    // 
    // Find best motif from running EM from each starting point.
    //
    double best_sig = BIG;		/* best motif significance */
    int i_start;			/* index in s_points or masks */
#ifdef PARALLEL
    /* Check whether to parallelize this loop. */
    start_start = mpMyID();

    /* Make sure everybody has something to do. */
    if (start_start >= n_starts) start_start = n_starts-1;

    /* Divide the various starting points (or masks) among processors. */
    for (i_start=start_start; i_start < n_starts; i_start += incr) {
#else
    for (i_start=0; i_start<n_starts; i_start++) {
#endif /* PARALLEL */

      //
      // Initialize the model or the mask.
      //
      S_POINT *s_point = NULL;
      if (meme_classic) {
	// MEME CLASIC: initialize the model from the starting point
	s_point = s_points+i_start;	/* current starting point */
	if (! init_model(s_point, model, dataset, imotif)) continue;
      } else {
        // NEW MEME: get the next mask
        mask = get_nth_string(i_start, dataset->masks);
fprintf(stderr, "mask %s\n", mask);
      }

      /* Count iters per loop. */
      model->iter = 0;

      //
      // Run EM from starting point.
      //
      if (meme_classic) {
        /* MEME CLASSIC: Run EM from the starting model */
        em(model, dataset, NULL);
      } else {
        // NEW MEME: Find best starting point for mask and run EM.
        get_start_from_mask_and_run_em(model, dataset, neg_dataset, NULL, mask);
        model->imotif = imotif;
      }

      /* Keep track of the total number of EM iterations. */
      iter += model->iter;

      // If requested, print the final MEME site predictions (for the "best"
      // starting point after EM has been completed)...
      // Retrieve the array of sites predicted by the model:
      if (meme_classic && dataset->print_pred) {
        P_PROB pred_sites = model->maxima;
        int n_psites = model->nsites_dis;
        fprintf(stdout,
                "\nPREDICTED SITES AFTER EM FROM STARTING POINT WITH W = %i AND"
                " NSITES = %f:\n", s_point->w0, s_point->nsites0); //model->w, n_psites);
        print_site_array(pred_sites, n_psites, stdout, model->w, dataset);
        fprintf(stdout, "MODEL SIGNIFICANCE = %f\n", model->logev);
      } 

      // save model if best so far
      double sig = model->logev;
      if (sig < best_sig) {
        SWAP(MODEL*, model, best_model);	/* save model as best_model */
        best_sig = sig;				// new best significance
      }

    } // END find a model loop

    /* found the best model */
    SWAP(MODEL*, model, best_model);

    // Set the number of multiple tests in the global and in the model.
    if (!meme_classic) {
#ifdef PARALLEL
      if (mpMyID() >= n_starts) set_n_mult_tests(0);	// This processor was redundant!
#endif
      model->n_mult_tests = get_n_mult_tests();	// set mult tests for this model (on this processor)
    }

#ifdef PARALLEL
    /* Do the reduction. */
    reduce_across_models(model, dataset);

#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: past reduction\n", mpMyID()); fflush(stderr);
    fprintf(stderr, "%d: n_mult_tests %.0f\n", mpMyID(), model->n_mult_tests); fflush(stderr);
#endif 
#endif /* PARALLEL */

    // Adjust E-value of motif in NEW MEME.
    if (!meme_classic) {
      model->logev = model->logpv + log(model->n_mult_tests);
    }

    // Report best model found
    if (!NO_STATUS) {
      // note: llr has not yet been set for CLASSIC MEME
      fprintf(stderr, "\nBEST MOTIF %s n_mult_tests %.0f nsites %d LLR %.0e E-value %.2e\n\n", 
	model->cons, model->n_mult_tests, model->nsites_dis, model->llr, exp(model->logev));
    }

    /* quit if model has too few sites */
    if (model->nsites_dis < MINSITES) break;
#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: past few sites\n", mpMyID()); fflush(stderr);
#endif 

    /* quit if model fails E-value test */
    if (model->logev > log(dataset->evt)) break;
#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: past E-value\n", mpMyID()); fflush(stderr);
#endif 

    /* Store the total number of EM's in the model. */
    model->iter = iter;

    /* ERASE the site and starts */
#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: at erase\n", mpMyID()); fflush(stderr);
#endif 
    erase(dataset, model);
#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: past erase\n", mpMyID()); fflush(stderr);
#endif 

    /* print results */
#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: at print results\n", mpMyID()); fflush(stderr);
#endif 
    if (!no_print) print_results(dataset, model, text_output);
#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: past print results\n", mpMyID()); fflush(stderr);
#endif 
    if (!no_print && TEXT_ONLY==FALSE) record_results(dataset, model, motif_summaries);

    /* stop if out of time */
    if (dataset->max_time && imotif<nmotifs) { 	/* considering another motif */
      stop_time = myclock()/1E6;		/* current time */
#ifdef PARALLEL
      /* use stop_time from process 0 to avoid it stopping while others continue */
#ifdef DEBUG_PARALLEL
      fprintf(stderr, "%d: time broadcast size %ld\n", mpMyID(),sizeof(stop_time)); fflush(stderr);
#endif 
      mpBroadcast((void *)&stop_time, sizeof(stop_time), 0);
#ifdef DEBUG_PARALLEL
      fprintf(stderr, "%d: past time broadcast\n", mpMyID()); fflush(stderr); 
#endif 
#endif
      /* record time if this is motif 1 */
      if (imotif == 1) m1time = stop_time;
      if ((dataset->max_time - stop_time) < m1time) {
        ++imotif;				/* this motif OK */
        break;
      }
    } /* check time */

    // MEME CLASSIC: The s_points for the current motif are no longer needed => delete them:
    if (meme_classic) {
      int sp_idx;
      for (sp_idx = 0; sp_idx < n_starts; sp_idx++) {
	free_s_point(&(s_points[sp_idx]));
      }
      myfree(s_points);
    }
    
#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: past check time\n", mpMyID()); fflush(stderr);
#endif 
  } /* nmotifs loop */
  --imotif;				/* number of motifs found */

  /* print the motif block diagrams using all the motifs */
#ifdef DEBUG_PARALLEL
  fprintf(stderr, "%d: At print summary\n", mpMyID()); fflush(stderr);
#endif
  if (!no_print && imotif)
     print_summary(model, dataset, los, imotif, pv, text_output);

  // Record the reason for stopping
#ifdef DEBUG_PARALLEL
  fprintf(stderr, "%d: At print stop reason\n", mpMyID()); fflush(stderr);
#endif
  #define MAX_REASON_LENGTH 255
  char stopping_reason[MAX_REASON_LENGTH];
  if (n_starts == 0) {
    snprintf(
      stopping_reason,
      MAX_REASON_LENGTH,
      "Stopped because couldn't find any more starting points for EM."
    );
  } else if (imotif == nmotifs) {
    snprintf(
      stopping_reason,
      MAX_REASON_LENGTH,
      "Stopped because nmotifs = %d reached.",
      nmotifs
    );
  } else if (dataset->max_time && (dataset->max_time - stop_time) < m1time) {
    snprintf(
      stopping_reason,
      MAX_REASON_LENGTH,
      "Stopped because would probably run out of time (%.2f secs).",
      dataset->max_time
    );
  } else if (model->nsites_dis < MINSITES) {
    snprintf(
      stopping_reason,
      MAX_REASON_LENGTH,
      "Stopped because next motif has fewer than %d sites.",
      MINSITES
    );
  } else {
    snprintf(
      stopping_reason,
      MAX_REASON_LENGTH,
      "Stopped because motif E-value > %8.2e.",
      dataset->evt
    );
  }
  /* print reason for stopping */
  fprintf(text_output, "\n");
  PSTARS(text_output);
  fprintf(text_output, "%s\n", stopping_reason);
  PSTARS(text_output);
  fflush(text_output);

#ifdef UNIX
  if (!no_print) {
    #define MAX_HOSTNAME 255
    char hostname[MAX_HOSTNAME];
    int result = gethostname(hostname, MAX_HOSTNAME);
    if (result < 0) {
      // gethostname failed, but we don't really care why
      fprintf(text_output, "\nCPU: unknown\n\n");
    }
    else {
      fprintf(text_output, "\nCPU: %s\n\n", hostname);
    }
  }
#else
  if (!no_print) fprintf(text_output, "\nCPU: unknown\n\n");
#endif /* UNIX */
  PSTARS(text_output);

  if (!NO_STATUS) fprintf(stderr, "\n");

  /* Print results in XML and HTML format */
  if (!no_print && TEXT_ONLY == FALSE) {

#ifdef DEBUG_PARALLEL
  fprintf(stderr, "%d: At make_path_to_file\n", mpMyID()); fflush(stderr);
#endif

    char * stylesheet_path = make_path_to_file(get_meme_etc_dir(), stylesheet_filename);
    char * xml_path = make_path_to_file(output_dirname, xml_filename);
    char * html_path = make_path_to_file(output_dirname, html_filename);
    char * helpimg_path = make_path_to_file(get_meme_etc_dir(), helpimg_filename);
    char * helpimg_copy_path = make_path_to_file(output_dirname, helpimg_filename);

#ifdef DEBUG_PARALLEL
  fprintf(stderr, "%d: At print_meme_file_xml\n", mpMyID()); fflush(stderr);
#endif

    print_meme_file_xml(
      model,
      dataset,
      los,
      imotif,
      motif_summaries,
      stopping_reason,
      xml_path
    );

#ifdef DEBUG_PARALLEL
  fprintf(stderr, "%d: At print_meme_file_html\n", mpMyID()); fflush(stderr);
#endif

    print_xml_filename_to_filename_using_stylesheet(
      xml_path,
      stylesheet_path, 
      html_path
    );
    // Copy XML to HTML stylesheets to output directory
    copy_file(helpimg_path, helpimg_copy_path);

#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: At free stylesheet_path\n", mpMyID()); fflush(stderr);
#endif

    myfree(stylesheet_path);

#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: At free helpimg_path\n", mpMyID()); fflush(stderr);
#endif

    myfree(helpimg_path);

#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: At free helpimg_copy_path\n", mpMyID()); fflush(stderr);
#endif

    myfree(helpimg_copy_path);

#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: At free xml_path\n", mpMyID()); fflush(stderr);
#endif

    myfree(xml_path);

#ifdef DEBUG_PARALLEL
    fprintf(stderr, "%d: At free html_path\n", mpMyID()); fflush(stderr);
#endif

    myfree(html_path);

    // Free arrays in motif_summaries
    //for (i = 0; i < imotif; i++) {
    for (i = 0; i < nmotifs; i++) {
      // FIXME jj:
      // it is width + 1 on the call to create_2array in display.c:record_results
      // I don't think the +1 is used but I've choosen to leave it in case
      // I've missed something
      free_2array(motif_summaries[i].pssm, motif_summaries[i].width + 1);
      free_2array(motif_summaries[i].psfm, motif_summaries[i].width + 1);
      myfree(motif_summaries[i].regexp);
      myfree(motif_summaries[i].sites);
    }
    myfree(motif_summaries);
  } // !no_print

  free_dataset(dataset);
  free_model(model);
  free_model(best_model);

#ifdef PARALLEL
#ifdef DEBUG_PARALLEL
  fprintf(stderr, "%d: At mpFinalize\n", mpMyID()); fflush(stderr);
  stderr = stderr_sav;
#endif
  mpFinalize();
#endif

  return(0);
} /* main */


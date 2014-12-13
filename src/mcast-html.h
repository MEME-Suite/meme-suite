#ifndef MCAST_HTML_H
#define MCAST_HTML_H

#include "mcast-match.h"
#include "mhmmscan.h"

/**********************************************************************
 * This function saves MCAST results as an HTML file
 *********************************************************************/
void print_mcast_matches_as_html(
  MCAST_MATCH_T **mcast_matches,
  int num_matches,
  ARRAY_T *bgfreq,
  MOTIF_T *motifs,
  int num_motifs,
  int num_seqs, 
  long num_residues,
  MHMMSCAN_OPTIONS_T *options
);
#endif

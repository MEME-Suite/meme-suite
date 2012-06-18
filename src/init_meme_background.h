#ifndef INIT_MEME_BACKGROUND
#define INIT_MEME_BACKGROUND

#include "meme.h"

void init_meme_background (
  char *bfile,		/* background model file */
  BOOLEAN rc,		/* average reverse comps */
  DATASET *dataset	/* the dataset */
);

PRIORS *create_priors(
  PTYPE ptype,		/* type of prior to use */
  double beta,		/* beta for dirichlet priors;
  			< 0 only returns alphabet */
  DATASET *dataset,	/* the dataset */
  char *plib_name	/* name of prior library */
);

void erase( 
  DATASET *dataset,	/* the dataset */
  MODEL *model		/* the model */
);

#endif

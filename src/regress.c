#include "macros.h"
#include "log_erfc.h"

/*
	regress

	Least squares regression on points (x,y) to give
		y = mx + b

	Returns the root mean squared error of the fit.
*/
double regress(
  int n,			/* number of points */
  double *x,			/* x values */
  double *y,			/* y values */
  double *m,			/* slope */
  double *b 			/* y intercept */
)
{
  int i;
  double sx=0, sy=0, sxx=0, sxy=0;
  double mse=0;

  for (i=0; i<n; i++) {
    sx += x[i];
    sy += y[i];
    sxx += x[i]*x[i];
    sxy += x[i]*y[i];
  }

  double denom = n*sxx - sx*sx;
  if (denom != 0) {
    *m = (n*sxy - sy*sx) / denom;
    *b = (sy - *m*sx)/n;
  } else {
    *m = 0;
    *b = 0;
  }

  for (i=0; i<n; i++) {
    double err = y[i] - (*m*x[i] + *b);
    mse += err * err;
  }
  mse = sqrt(mse);
  mse /= n;

  return mse;
}
/*
	w_regress

	Weighted least squares regression on points (x,y,w) to give
		y = mx + b

	Returns the weighted root mean squared error of the fit.
*/
double w_regress(
  int n,			/* number of points */
  double *x,			/* x values */
  double *y,			/* y values */
  double *w,			/* weights */
  double *m,			/* slope */
  double *b 			/* y intercept */
)
{
  int i;
  double s=0, sx=0, sy=0, sxx=0, sxy=0;
  double mse=0;

  for (i=0; i<n; i++) {
    double ww = w[i];
    s += ww;
    sx += x[i]*ww;
    sy += y[i]*ww;
    sxx += x[i]*x[i]*ww;
    sxy += x[i]*y[i]*ww;
  }

  double denom = s*sxx - sx*sx;
  if (denom != 0) {
    *m = (s*sxy - sx*sy) / denom;
    *b = (sxx*sy - sx*sxy)/ denom;
  } else {
    *m = 0;
    *b = 0;
  }

  for (i=0; i<n; i++) {
    double err = (y[i] - (*m*x[i] + *b)) * w[i];
    mse += err * err;
  }
  mse = sqrt(mse);
  mse /= n;

  return mse;
}

/******************************************************************************
*	pearson_correlation
*	
*	Returns the sample Pearson correlation coefficient of two sets of points	
*	and computes an estimate of its significance (that it is large, one-tailed) 
*	using the Fisher transform.  Also computes the regression line
*	and its mean-squared error unless those variables are null.
*
******************************************************************************/
double pearson_correlation(
  int n,			/* number of points */
  double *x,			/* x values */
  double *y,			/* y values */
  double *m,			/* slope */
  double *b,			/* intercept */
  double *mse,			/* mean-squared error */
  double *log_pv 		/* log of Fisher transform p-value */
)
{
  int i;
  double sx=0, sy=0, sxy=0, sxx=0, syy=0; 
  double r=0;		// correlation
  double z=0;		// Fisher transform of r


  for (i=0; i<n; i++) {
    sx += x[i];
    sy += y[i];
    sxy += x[i]*y[i];
    sxx += x[i]*x[i];
    syy += y[i]*y[i];
  }

  // Get regression line.
  if (m != NULL && b != NULL) {
    double denom = n*sxx - sx*sx;
    if (denom != 0) {
      *m = (n*sxy - sx*sy) / denom;
      *b = (sy - *m*sx) / n;
    } else {
      *m = 0;
      *b = 0;
    }

    // Get mean-squared error.
    if (mse != NULL) {
      for (i=0; i<n; i++) {
	double err = y[i] - (*m*x[i] + *b);
	*mse += err * err;
      }
      *mse = sqrt(*mse);
      *mse /= n;
    }
  }

  // Pearson sample correlation coefficient
  double denom = (n*sxx - sx*sx) * (n*syy - sy*sy);
  r = denom == 0 ? 0 : (n*sxy - sx*sy) / sqrt(denom);
//FIXME
//fprintf(stderr, "(n*sxx - sx*sx) %g (n*syy - sy*sy) %g r %g (1-r) %g\n", (n*sxx - sx*sx) , (n*syy - sy*sy), r, 1-r);

  // Estimate the signficance.
  if (n < 3) {
    *log_pv = 0;		// Can't estimate on fewer than 3 points.
  } else if (r < 1) {
    z = 0.5*sqrt(n-3)*log((1+r)/(1-r));
    *log_pv = log(0.5) + log_erfc(z/sqrt(2));	// Right tail of normal.
  } else {
    *log_pv = -BIG;		// p-value is 0
  }
//FIXME
//fprintf(stderr, "(n*sxx - sx*sx) %g (n*syy - sy*sy) %g r %g (1-r) %g\n", (n*sxx - sx*sx) , (n*syy - sy*sy), r, 1-r);

  return r;
}

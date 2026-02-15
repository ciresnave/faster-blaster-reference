/* dlarrt - Eigenvalue thresholding and root computation
 * Applies tolerance thresholds to eigenvalue roots */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarrt_(int *n, double *d, double *e, double *rtol1,
                           double *rtol2, int *offset, int *cnt, int *nval,
                           int *indx, int *ndim, int *rindex, int *pindex,
                           int *iblock, int *indexw, double *dstats,
                           int *info) {
  int nn = *n;
  double tol1 = *rtol1;
  double tol2 = *rtol2;
  int off = *offset;

  *info = 0;
  if (nn <= 0) {
    *cnt = 0;
    return;
  }

  int count = 0;

  // Apply thresholds to diagonal elements
  for (int i = 0; i < nn; i++) {
    double val = d[i];
    double threshold = tol1 * fabs(val);

    // Check if within tolerance
    if (fabs(val) > threshold) {
      indx[count] = i + off;
      if (rindex)
        rindex[count] = i;
      count++;
    }
  }

  *cnt = count;
  *nval = count;
}



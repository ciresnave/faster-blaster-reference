/* slarrt - Eigenvalue thresholding and root computation (single precision)
 * Applies tolerance thresholds to eigenvalue roots */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarrt_(int *n, float *d, float *e, float *rtol1,
                           float *rtol2, int *offset, int *cnt, int *nval,
                           int *indx, int *ndim, int *rindex, int *pindex,
                           int *iblock, int *indexw, float *dstats, int *info) {
  int nn = *n;
  float tol1 = *rtol1;
  float tol2 = *rtol2;
  int off = *offset;

  *info = 0;
  if (nn <= 0) {
    *cnt = 0;
    return;
  }

  int count = 0;

  // Apply thresholds to diagonal elements
  for (int i = 0; i < nn; i++) {
    float val = d[i];
    float threshold = tol1 * fabsf(val);

    // Check if within tolerance
    if (fabsf(val) > threshold) {
      indx[count] = i + off;
      if (rindex)
        rindex[count] = i;
      count++;
    }
  }

  *cnt = count;
  *nval = count;
}



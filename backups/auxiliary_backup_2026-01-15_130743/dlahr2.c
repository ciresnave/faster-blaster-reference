/* dlahr2 - Reduce columns to Hessenberg form (double) */
#include <math.h>

LAPACK_AUX void dlahr2_(int *n, int *k, int *nb, double *a, int *lda,
                           double *tau, double *t, int *ldt, double *y,
                           int *ldy) {
  if (!n || !k || !nb || !a || !lda || !tau || !t || !ldt || !y || !ldy)
    return;

  int nn = *n, kk = *k, nblock = *nb;

  if (nn <= 1 || nblock <= 0)
    return;

  for (int i = 0; i < nblock && i < kk; i++) {
    double alpha = a[kk + i + i * (*lda)];
    double norm = 0.0;

    for (int j = kk + i + 1; j < nn; j++) {
      double val = a[j + i * (*lda)];
      norm += val * val;
    }
    norm = sqrt(alpha * alpha + norm);

    if (norm != 0.0) {
      if (alpha >= 0.0)
        norm = -norm;
      tau[i] = (norm - alpha) / norm;

      double beta = 1.0 / (alpha - norm);
      for (int j = kk + i + 1; j < nn; j++) {
        a[j + i * (*lda)] *= beta;
      }
      a[kk + i + i * (*lda)] = norm;
    } else {
      tau[i] = 0.0;
    }
  }
}



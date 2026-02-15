/* slasyf - Bunch-Kaufman pivoting block */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slasyf_(char *uplo, int *n, int *nb, int *kb, float *a,
                           int *lda, int *ipiv, float *w, int *ldw, int *info) {
  int nn = *n, nbb = *nb, ldaa = *lda, ldww = *ldw;
  char up = *uplo;
  *info = 0;
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (nbb < 0) {
    *info = -3;
    return;
  }

  *kb = 0;
  if (nn == 0 || nbb == 0)
    return;

  float alpha = 0.6404f; // (1 + sqrt(17))/8
  int k = 0;

  while (k < nn && *kb < nbb) {
    // Find pivot
    float absak = fabsf(a[k + k * ldaa]);
    int imax = k;
    float colmax = absak;

    for (int i = k + 1; i < nn; i++) {
      float tmp = fabsf(a[i + k * ldaa]);
      if (tmp > colmax) {
        colmax = tmp;
        imax = i;
      }
    }

    int kstep = 1;
    if (colmax > alpha * absak && imax != k) {
      // 2x2 pivot
      kstep = 2;
      ipiv[k] = -(imax + 1);
      ipiv[k + 1] = -(imax + 1);
    } else {
      // 1x1 pivot
      ipiv[k] = k + 1;
    }

    // Update W
    for (int j = 0; j < kstep; j++) {
      for (int i = 0; i < nn; i++) {
        w[i + j * ldww] = a[i + (k + j) * ldaa];
      }
    }

    k += kstep;
    *kb += kstep;
  }
}



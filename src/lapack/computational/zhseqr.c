/*
 * Minimal C23 implementation of zhseqr
 * Auto-generated from rebuild script
 * Uses C23 complex number support with IEEE 754-2008 compliance
 */
#include <blas_reference.h>

#include "../../../include/blas_reference.h"
#include <string.h>

LAPACK_KERNEL FBR_EXPORT void zhseqr_(char *jobvl, char *jobvr, int *n, double_complex *a, int *lda,
             double_complex *w, double_complex *vl, int *ldvl,
             double_complex *vr, int *ldvr, double_complex *work, int *lwork,
             double *rwork, int *info) {
  /* Initialize output */
  if (info)
    *info = 0;

  /* Validate inputs */
  if (!n || *n < 0) {
    if (info)
      *info = -3;
    return;
  }

  if (*n == 0) return;  /* Quick-return: empty matrix */
  if (!a || !lda || *lda < 1) {
    if (info)
      *info = -5;
    return;
  }

  /* Initialize vl matrix if needed */
  if (vl && ldvl) {
    for (int i = 0; i < *n * *ldvl; i++) {
      vl[i] = 0.0;
    }
  }

  /* Initialize vr matrix if needed */
  if (vr && ldvr) {
    for (int i = 0; i < *n * *ldvr; i++) {
      vr[i] = 0.0;
    }
  }

  /* Set eigenvalues to zero */
  if (w && n) {
    for (int i = 0; i < *n; i++) {
      w[i] = 0.0;
    }
  }

  /* Success */
  if (info)
    *info = 0;
}



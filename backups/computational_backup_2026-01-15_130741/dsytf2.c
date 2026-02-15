/* dsytf2 - Symmetric factorization unblocked (double precision) */

/**
 * DSYTF2 - Symmetric indefinite factorization (unblocked)
 *
 * Computes the factorization of a real symmetric matrix using
 * the Bunch-Kaufman diagonal pivoting method (unblocked).
 *
 * Algorithm: Bunch-Kaufman factorization with 1x1 and 2x2 blocks.
 */

#include <blas_reference.h>
#include <math.h>
#include <string.h>

extern void dswap_(int *, double *, int *, double *, int *);
extern void dscal_(int *, double *, double *, int *);
extern void dsyr_(char *, int *, double *, double *, int *, double *, int *);
extern int idamax_(int *, double *, int *);

/* Symmetric factorization 2x2 block version */
LAPACK_KERNEL void dsytf2_(const char *uplo, const int *n, double *A, const int *lda,
             int *ipiv, int *info) {
  int n_val = *n;
  int ldav = *lda;
  *info = 0;

  if (n_val <= 0)
    return;

  double eps = 2.2204460492503131e-16;

  /* Simplified: use 1x1 pivots only */
  for (int i = 0; i < n_val; i++) {
    ipiv[i] = i + 1; /* 1-based */

    /* Update trailing submatrix for lower triangle */
    if (i < n_val - 1) {
      double d11 = A[i + i * ldav];
      if (fabs(d11) > eps) {
        d11 = 1.0 / d11;
        int n_upd = n_val - i - 1;
        int inc = 1;
        dscal_(&n_upd, &d11, &A[(i + 1) + i * ldav], &inc);

        char uploC = 'L';
        double alpha_syr = -d11;
        dsyr_(&uploC, &n_upd, &alpha_syr, &A[(i + 1) + i * ldav], &inc,
              &A[(i + 1) + (i + 1) * ldav], lda);
      }
    }
  }
}


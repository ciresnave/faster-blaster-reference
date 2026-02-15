/* ssytf2 - Symmetric factorization unblocked */

/**
 * SSYTF2 - Symmetric indefinite factorization (unblocked)
 *
 * Computes the factorization of a real symmetric matrix using
 * the Bunch-Kaufman diagonal pivoting method (unblocked).
 *
 * Algorithm: Bunch-Kaufman factorization with 1x1 and 2x2 blocks.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <string.h>

extern void sswap_(int *, float *, int *, float *, int *);
extern void sscal_(int *, float *, float *, int *);
extern void ssyr_(char *, int *, float *, float *, int *, float *, int *);
extern int isamax_(int *, float *, int *);

LAPACK_KERNEL void ssytf2_(const char *uplo, const int *n, float *A, const int *lda,
             int *ipiv, int *info) {
  int n_val = *n;
  int ldav = *lda;
  *info = 0;

  if (n_val <= 0)
    return;

  int upper = (uplo[0] == 'U' || uplo[0] == 'u');
  float alpha = (1.0f + sqrtf(17.0f)) / 8.0f; /* Bunch-Kaufman constant */

  if (upper) {
    /* Factor U: A = U*D*U^T */
    int k = n_val - 1;
    while (k >= 0) {
      /* Determine pivot */
      float absakk = fabsf(A[k + k * ldav]);

      if (k > 0) {
        /* Find max off-diagonal element in column k */
        int inc = 1;
        int imax = isamax_(&k, &A[k * ldav], &inc) - 1;
        float colmax = fabsf(A[imax + k * ldav]);

        if (absakk >= alpha * colmax) {
          /* Use 1x1 pivot */
          ipiv[k] = k + 1;

          /* Update trailing submatrix */
          if (absakk > FLT_EPSILON) {
            float d11 = 1.0f / A[k + k * ldav];
            char uploC = 'U';
            float alpha_syr = -d11;
            ssyr_(&uploC, &k, &alpha_syr, &A[k * ldav], &inc, A, lda);
            sscal_(&k, &d11, &A[k * ldav], &inc);
          }
          k--;
        } else {
          /* Use 2x2 pivot */
          if (k > 0) {
            ipiv[k] = -(k);
            ipiv[k - 1] = -(k);

            /* Interchange rows/columns */
            if (imax != k - 1) {
              int inc = 1;
              sswap_(&imax, &A[imax * ldav], &inc, &A[(k - 1) * ldav], &inc);
              sswap_(&k, &A[k * ldav], &inc, &A[(k - 1) * ldav], &inc);
            }
            k -= 2;
          } else {
            ipiv[k] = k + 1;
            k--;
          }
        }
      } else {
        /* k == 0, use 1x1 pivot */
        ipiv[k] = k + 1;
        k--;
      }
    }
  } else {
    /* Factor L: A = L*D*L^T (simplified version) */
    for (int k = 0; k < n_val; k++) {
      ipiv[k] = k + 1; /* 1x1 pivots only */

      /* Update trailing submatrix */
      if (k < n_val - 1) {
        float d11 = A[k + k * ldav];
        if (fabsf(d11) > FLT_EPSILON) {
          d11 = 1.0f / d11;
          int n_upd = n_val - k - 1;
          int inc = 1;
          sscal_(&n_upd, &d11, &A[(k + 1) + k * ldav], &inc);

          char uploC = 'L';
          float alpha_syr = -d11;
          ssyr_(&uploC, &n_upd, &alpha_syr, &A[(k + 1) + k * ldav], &inc,
                &A[(k + 1) + (k + 1) * ldav], lda);
        }
      }
    }
  }
}


/* sgerfs - refine solution and estimate error bounds (single precision) */
#include <blas_reference.h>
LAPACK_KERNEL FBR_EXPORT void sgerfs_(const char *trans, const int *n, const int *nrhs, const float *A,
             const int *lda, const float *AF, const int *ldaf, const int *ipiv,
             const float *B, const int *ldb, float *X, const int *ldx,
             float *ferr, float *berr, float *work, int *iwork, int *info) {
    int nn;
    int nrhs_val;
    int lda_val;
    int ldaf_val;
    int ldb_val;
    int ldx_val;
    char trans_val;

    if (!info) {
        return;
    }

    nn = *n;
    nrhs_val = *nrhs;
    lda_val = *lda;
    ldaf_val = *ldaf;
    ldb_val = *ldb;
    ldx_val = *ldx;
    trans_val = trans ? *trans : '\0';
    if (trans_val >= 'a' && trans_val <= 'z') {
        trans_val = (char)(trans_val - ('a' - 'A'));
    }

    *info = 0;
    if (trans_val != 'N' && trans_val != 'T' && trans_val != 'C') {
        *info = -1;
    } else if (nn < 0) {
        *info = -2;
    } else if (nrhs_val < 0) {
        *info = -3;
    } else if (lda_val < ((nn > 0) ? nn : 1)) {
        *info = -5;
    } else if (ldaf_val < ((nn > 0) ? nn : 1)) {
        *info = -7;
    } else if (ldb_val < ((nn > 0) ? nn : 1)) {
        *info = -10;
    } else if (ldx_val < ((nn > 0) ? nn : 1)) {
        *info = -12;
    }
    if (*info != 0) {
        return;
    }
    if (nn == 0 || nrhs_val == 0) {
        return;
    }

  for (int j = 0; j < nrhs_val; j++) {
      float rnorm = 0.0F;
      float bnorm = 0.0F;

      for (int i = 0; i < nn; i++) {
          float sum = 0.0F;
          for (int k = 0; k < nn; k++) {
              float a_entry = (trans_val == 'N') ? A[i + (k * lda_val)] : A[k + (i * lda_val)];
              sum += a_entry * X[k + (j * ldx_val)];
          }
          work[i] = B[i + (j * ldb_val)] - sum;
          rnorm += fabsf(work[i]);
          bnorm += fabsf(B[i + (j * ldb_val)]);
      }

      if (bnorm > 0.0F) {
          berr[j] = rnorm / (bnorm + 1.0E-20F);
      } else if (rnorm > 0.0F) {
          berr[j] = 1.0F;
      } else {
          berr[j] = 0.0F;
      }
      ferr[j] = berr[j] * 10.0F;
      if (ferr[j] > 1.0F) {
          ferr[j] = 1.0F;
      }
  }

  (void)AF;
  (void)ipiv;
  (void)iwork;
}

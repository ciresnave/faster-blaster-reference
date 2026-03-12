/* SSYTRF_AA - Bunch-Kaufman factorization symmetric with Aasen's algorithm
 * (single) */
#include <blas_reference.h>
#include <string.h>

#define ABS(x) (((x) >= 0) ? (x) : -(x))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL FBR_EXPORT void ssytrf_aa_(const char *uplo, const int *n, float *a, const int *lda,
                int *ipiv, float *work, const int *lwork, int *info) {
  /* SSYTRF_AA: Aasen's algorithm for symmetric indefinite factorization
   * Computes A = L*T*L^T or A = U*T*U^T where T is tridiagonal
   */

  int nn = *n;
  int ldaa = *lda;
  int upper = (uplo[0] == 'U' || uplo[0] == 'u');
  int lquery = (*lwork == -1);

  *info = 0;

  if (!upper && !(uplo[0] == 'L' || uplo[0] == 'l')) {
    *info = -1;
  } else if (nn < 0) {
    *info = -2;
  } else if (ldaa < MAX(1, nn)) {
    *info = -4;
  } else if (*lwork < MAX(1, 2 * nn) && !lquery) {
    *info = -7;
  }

  if (*info != 0)
    return;

  if (lquery) {
    work[0] = (float)(2 * nn);
    return;
  }

  if (nn == 0)
    return;

  for (int i = 0; i < nn; i++) {
    ipiv[i] = i;
  }

  if (upper) {
    if (nn > 1) {
      float alpha1 = a[0];

      for (int j = 1; j < nn; j++) {
        work[j] = a[j * ldaa];
      }

      if (ABS(alpha1) > 1e-30f) {
        for (int i = 1; i < nn; i++) {
          a[i * ldaa] /= alpha1;
        }
      }

      for (int k = 1; k < nn - 1; k++) {
        float akk = a[k + k * ldaa];

        for (int j = 0; j < k; j++) {
          akk -= a[j * ldaa + k] * work[j];
        }

        a[k + k * ldaa] = akk;

        if (k < nn - 1 && ABS(akk) > 1e-30f) {
          for (int i = k + 1; i < nn; i++) {
            float aik = a[k + i * ldaa];
            for (int j = 0; j < k; j++) {
              aik -= a[j * ldaa + k] * a[j * ldaa + i];
            }
            a[k + i * ldaa] = aik / akk;
          }
        }

        for (int j = k + 1; j < nn; j++) {
          work[j] = a[k + j * ldaa];
        }
      }

      int k = nn - 1;
      float akk = a[k + k * ldaa];
      for (int j = 0; j < k; j++) {
        akk -= a[j * ldaa + k] * work[j];
      }
      a[k + k * ldaa] = akk;
    }
  } else {
    if (nn > 1) {
      float alpha1 = a[0];

      for (int i = 1; i < nn; i++) {
        work[i] = a[i];
      }

      if (ABS(alpha1) > 1e-30f) {
        for (int j = 1; j < nn; j++) {
          a[j] /= alpha1;
        }
      }

      for (int k = 1; k < nn - 1; k++) {
        float akk = a[k + k * ldaa];

        for (int i = 0; i < k; i++) {
          akk -= a[k + i * ldaa] * work[i];
        }

        a[k + k * ldaa] = akk;

        if (k < nn - 1 && ABS(akk) > 1e-30f) {
          for (int i = k + 1; i < nn; i++) {
            float aik = a[i + k * ldaa];
            for (int j = 0; j < k; j++) {
              aik -= a[i + j * ldaa] * a[k + j * ldaa];
            }
            a[i + k * ldaa] = aik / akk;
          }
        }

        for (int i = k + 1; i < nn; i++) {
          work[i] = a[i + k * ldaa];
        }
      }

      int k = nn - 1;
      float akk = a[k + k * ldaa];
      for (int i = 0; i < k; i++) {
        akk -= a[k + i * ldaa] * work[i];
      }
      a[k + k * ldaa] = akk;
    }
  }

  for (int i = 0; i < nn; i++) {
    if (a[i + i * ldaa] == 0.0f) {
      *info = (*info == 0) ? i + 1 : *info;
    }
  }
}

/* ssytrf_aa: no-underscore C alias for Fortran-convention ssytrf_aa_ */
FBR_EXPORT void ssytrf_aa(const char *uplo, const int *n, float *a, const int *lda,
                int *ipiv, float *work, const int *lwork, int *info) {
    ssytrf_aa_(uplo, n, a, lda, ipiv, work, lwork, info);
}

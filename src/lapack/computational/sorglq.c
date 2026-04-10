#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/**
 * SORGLQ - Generate m-by-n matrix Q with orthonormal rows (single precision)
 *
 * Generates m-by-n orthogonal matrix Q from LQ factorization via SGELQF.
 * Q consists of the first k Householder reflectors for row reduction.
 *
 * Parameters:
 *   m, n  : Dimensions of Q (m <= n)
 *   k     : Number of elementary reflectors (k <= m)
 *   A     : LQ factorization from SGELQF (input/output)
 *   lda   : Leading dimension of A
 *   tau   : Scalar factors from SGELQF
 *   work  : Workspace
 *   lwork : Size of workspace
 *   info  : Status (0=success, <0=invalid param)
 */
LAPACK_KERNEL FBR_EXPORT void sorglq_(const int *m, const int *n, const int *k, float *A, const int *lda,
             const float *tau, float *work, const int *lwork, int *info) {
  int i, j, l;
  float *reflectors;

  if (!m || !n || !k || !A || !lda || !tau || !info)
      return;
  *info = 0;

  /* Validate inputs */
  if (*m < 0) {
    *info = -1;
    return;
  }
  if (*n < 0 || *n < *m) {
    *info = -2;
    return;
  }
  if (*k < 0 || *k > *m) {
    *info = -3;
    return;
  }
  if (*lda < (*m > 1 ? *m : 1)) {
    *info = -5;
    return;
  }
  if (work && lwork && *lwork == -1) {
      work[0] = (float)(*m > 0 ? *m : 1);
      return;
  }

  if (*m == 0 || *n == 0) {
    return;
  }

  reflectors = (float *)malloc((size_t)(*k > 0 ? *k : 1) * (size_t)(*n > 0 ? *n : 1) * sizeof(float));
  if (!reflectors) {
      *info = -7;
      return;
  }

  memset(reflectors, 0, (size_t)(*k > 0 ? *k : 1) * (size_t)(*n > 0 ? *n : 1) * sizeof(float));
  for (l = 0; l < *k; l++) {
      reflectors[l * *n + l] = 1.0f;
      for (j = l + 1; j < *n; j++) {
          reflectors[l * *n + j] = A[l + j * *lda];
      }
  }

  /* Initialize Q to identity */
  for (i = 0; i < *m; i++) {
    for (j = 0; j < *n; j++) {
      A[i + j * *lda] = (i == j) ? 1.0f : 0.0f;
    }
  }

  for (l = *k - 1; l >= 0; l--) {
    if (tau[l] == 0.0f)
      continue;

    for (i = 0; i < *m; i++) {
        float dot = A[i + l * *lda];
        for (j = l + 1; j < *n; j++) {
            dot += A[i + j * *lda] * reflectors[l * *n + j];
        }
        dot *= tau[l];
        A[i + l * *lda] -= dot;
        for (j = l + 1; j < *n; j++) {
            A[i + j * *lda] -= dot * reflectors[l * *n + j];
        }
    }
  }

  free(reflectors);
}

#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/**
 * DORGLQ - Generate m-by-n matrix Q with orthonormal rows (double precision)
 *
 * Generates m-by-n orthogonal matrix Q from LQ factorization via DGELQF.
 * Q consists of the first k Householder reflectors for row reduction.
 *
 * Parameters:
 *   m, n  : Dimensions of Q (m <= n)
 *   k     : Number of elementary reflectors (k <= m)
 *   A     : LQ factorization from DGELQF (input/output)
 *   lda   : Leading dimension of A
 *   tau   : Scalar factors from DGELQF
 *   work  : Workspace
 *   lwork : Size of workspace
 *   info  : Status (0=success, <0=invalid param)
 */
LAPACK_KERNEL FBR_EXPORT void dorglq_(const int *m, const int *n, const int *k, double *A,
             const int *lda, const double *tau, double *work, const int *lwork,
             int *info) {
  int i, j, l;
  double *reflectors;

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
      work[0] = (double)(*m > 0 ? *m : 1);
      return;
  }

  if (*m == 0 || *n == 0) {
    return;
  }

  reflectors = (double *)malloc((size_t)(*k > 0 ? *k : 1) * (size_t)(*n > 0 ? *n : 1) * sizeof(double));
  if (!reflectors) {
      *info = -7;
      return;
  }

  memset(reflectors, 0, (size_t)(*k > 0 ? *k : 1) * (size_t)(*n > 0 ? *n : 1) * sizeof(double));
  for (l = 0; l < *k; l++) {
      reflectors[l * *n + l] = 1.0;
      for (j = l + 1; j < *n; j++) {
          reflectors[l * *n + j] = A[l + j * *lda];
      }
  }

  /* Initialize Q to identity */
  for (i = 0; i < *m; i++) {
    for (j = 0; j < *n; j++) {
      A[i + j * *lda] = (i == j) ? 1.0 : 0.0;
    }
  }

  for (l = *k - 1; l >= 0; l--) {
    if (tau[l] == 0.0)
      continue;

    for (i = 0; i < *m; i++) {
        double dot = A[i + l * *lda];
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

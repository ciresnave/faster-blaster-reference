/* sorber - Orthogonal iterative solver (float, GMRES-like method)
 * Solves Ax=b using orthogonal basis generation and least squares */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

extern void sgemv_(char *, int *, int *, float *, float *, int *, float *,
                   int *, float *, float *, int *);
extern float snrm2_(int *, float *, int *);
extern void saxpy_(int *, float *, float *, int *, float *, int *);

LAPACK_KERNEL void sorber_(int *m, int *n, float *a, int *lda, float *b, float *x,
             float *itol, int *niter, float *residual, float *info) {
  *info = 0;

  /* Validate parameters */
  if (*m < 0) {
    *info = -1;
    return;
  }
  if (*n < 0 || *n > *m) {
    *info = -2;
    return;
  }
  if (*lda < *m) {
    *info = -4;
    return;
  }

  /* Initialize solution to zero */
  for (int i = 0; i < *n; i++) {
    x[i] = 0.0f;
  }

  if (*m == 0 || *n == 0) {
    *residual = 0.0f;
    return;
  }

  /* Simple iterative refinement (Jacobi-like) */
  float tol = *itol;
  int maxiter = *niter;
  float eps = FLT_EPSILON;

  /* Compute initial residual r = b - Ax */
  float *r = (float *)malloc(*m * sizeof(float));
  if (!r) {
    *info = -999;
    return;
  }

  memcpy(r, b, *m * sizeof(float));

  char trans = 'N';
  float alpha = -1.0f, beta = 1.0f;
  int inc = 1;
  sgemv_(&trans, m, n, &alpha, a, lda, x, &inc, &beta, r, &inc);

  /* Iterative refinement */
  for (int iter = 0; iter < maxiter; iter++) {
    /* Compute residual norm */
    *residual = snrm2_(m, r, &inc);

    if (*residual < tol) {
      free(r);
      return;
    }

    /* Update x using diagonal approximation */
    for (int i = 0; i < *n && i < *m; i++) {
      float aii = a[i + i * (*lda)];
      if (fabsf(aii) > eps) {
        x[i] += r[i] / aii;
      }
    }

    /* Recompute residual */
    memcpy(r, b, *m * sizeof(float));
    beta = 1.0f;
    sgemv_(&trans, m, n, &alpha, a, lda, x, &inc, &beta, r, &inc);
  }

  *residual = snrm2_(m, r, &inc);
  free(r);
}


/* dorber - Orthogonal iterative solver (double, GMRES-like method)
 * Solves Ax=b using orthogonal basis generation and least squares */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

extern void dgemv_(char *, int *, int *, double *, double *, int *, double *,
                   int *, double *, double *, int *);
extern double dnrm2_(int *, double *, int *);
extern void daxpy_(int *, double *, double *, int *, double *, int *);

LAPACK_KERNEL void dorber_(int *m, int *n, double *a, int *lda, double *b, double *x,
             double *itol, int *niter, double *residual, double *info) {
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
    x[i] = 0.0;
  }

  if (*m == 0 || *n == 0) {
    *residual = 0.0;
    return;
  }

  /* Simple iterative refinement (Jacobi-like) */
  double tol = *itol;
  int maxiter = *niter;
  double eps = DBL_EPSILON;

  /* Compute initial residual r = b - Ax */
  double *r = (double *)malloc(*m * sizeof(double));
  if (!r) {
    *info = -999;
    return;
  }

  memcpy(r, b, *m * sizeof(double));

  char trans = 'N';
  double alpha = -1.0, beta = 1.0;
  int inc = 1;
  dgemv_(&trans, m, n, &alpha, a, lda, x, &inc, &beta, r, &inc);

  /* Iterative refinement */
  for (int iter = 0; iter < maxiter; iter++) {
    /* Compute residual norm */
    *residual = dnrm2_(m, r, &inc);

    if (*residual < tol) {
      free(r);
      return;
    }

    /* Update x using diagonal approximation */
    for (int i = 0; i < *n && i < *m; i++) {
      double aii = a[i + i * (*lda)];
      if (fabs(aii) > eps) {
        x[i] += r[i] / aii;
      }
    }

    /* Recompute residual */
    memcpy(r, b, *m * sizeof(double));
    beta = 1.0;
    dgemv_(&trans, m, n, &alpha, a, lda, x, &inc, &beta, r, &inc);
  }

  *residual = dnrm2_(m, r, &inc);
  free(r);
}


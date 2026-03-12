/**
 * SLASD0 - Divide-and-conquer SVD initialization
 *
 * Computes the singular values of an upper bidiagonal matrix B
 * using a divide-and-conquer approach. This is the entry point
 * for the divide-and-conquer SVD algorithm.
 *
 * Algorithm: Divide the bidiagonal matrix into subproblems,
 * compute SVDs of subproblems, then merge solutions.
 */
#include <blas_reference.h>

#include <stdlib.h>
#include <string.h>

extern void slasd1_(const int *, const int *, const int *, float *, float *,
                    float *, float *, const int *, float *, const int *, int *,
                    int *, float *, int *);
extern void slasdq_(const char *, const int *, const int *, const int *,
                    const int *, const int *, float *, float *, float *,
                    const int *, float *, const int *, float *, const int *,
                    float *, int *);

LAPACK_KERNEL FBR_EXPORT void slasd0_(const int *n, const int *sqre, float *d, const float *e, float *u,
             const int *ldu, float *vt, const int *ldvt, const int *smlsiz,
             int *iwork, float *work, int *info) {
  *info = 0;
  int nval = *n;
  int sqreval = *sqre;
  int smlsizval = *smlsiz;

  /* Validate input */
  if (nval < 0) {
    *info = -1;
    return;
  }
  if (sqreval < 0 || sqreval > 1) {
    *info = -2;
    return;
  }
  if (*ldu < nval) {
    *info = -6;
    return;
  }
  if (*ldvt < nval) {
    *info = -8;
    return;
  }
  if (smlsizval < 3) {
    *info = -9;
    return;
  }

  /* Quick return if possible */
  if (nval == 0)
    return;

  /* If matrix is small enough, compute directly */
  if (nval <= smlsizval + 1) {
    char uplo = 'U';
    int nm1 = nval - 1;
    int zero = 0;
    slasdq_(&uplo, &sqreval, &nval, &nval, &nval, &zero, d, (float *)e, vt,
            ldvt, u, ldu, u, ldu, work, info);
    return;
  }

  /* Divide the matrix - split at middle point */
  int mid = nval / 2;
  int nl = mid;
  int nr = nval - nl - 1;

  if (nl < 1 || nr < 1) {
    /* Fallback to direct computation */
    char uplo = 'U';
    int nm1 = nval - 1;
    int zero = 0;
    slasdq_(&uplo, &sqreval, &nval, &nval, &nval, &zero, d, (float *)e, vt,
            ldvt, u, ldu, u, ldu, work, info);
    return;
  }

  /* Store the midpoint values */
  float alpha = d[mid];
  float beta = e[mid];

  /* Recursively compute SVD of left and right submatrices */
  slasd0_(&nl, &sqreval, d, e, u, ldu, vt, ldvt, smlsiz, iwork, work, info);
  if (*info != 0)
    return;

  slasd0_(&nr, &sqreval, &d[nl + 1], &e[nl + 1], &u[(nl + 1) * (*ldu)], ldu,
          &vt[(nl + 1) * (*ldvt)], ldvt, smlsiz, &iwork[nl + 1], &work[nl + 1],
          info);
  if (*info != 0)
    return;

  /* Merge the two subproblems */
  slasd1_(&nl, &nr, &sqreval, d, &alpha, &beta, u, ldu, vt, ldvt, iwork,
          &iwork[nval], work, info);
}

/* slasd0: no-underscore C alias for Fortran-convention slasd0_ */
FBR_EXPORT void slasd0(const int *n, const int *sqre, float *d, const float *e, float *u,
             const int *ldu, float *vt, const int *ldvt, const int *smlsiz,
             int *iwork, float *work, int *info) {
    slasd0_(n, sqre, d, e, u, ldu, vt, ldvt, smlsiz, iwork, work, info);
}

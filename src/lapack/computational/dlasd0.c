/**
 * DLASD0 - Divide-and-conquer SVD initialization (double precision)
 * Same algorithm as SLASD0 but with double precision arithmetic.
 */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"
#include <stdlib.h>
#include <string.h>

extern void dlasd1_(const int *, const int *, const int *, double *, double *,
                    double *, double *, const int *, double *, const int *,
                    int *, int *, double *, int *);
extern void dlasdq_(const char *, const int *, const int *, const int *,
                    const int *, const int *, double *, double *, double *,
                    const int *, double *, const int *, double *, const int *,
                    double *, int *);

LAPACK_KERNEL FBR_EXPORT void dlasd0_(const int *n, const int *sqre, double *d, const double *e,
             double *u, const int *ldu, double *vt, const int *ldvt,
             const int *smlsiz, int *iwork, double *work, int *info) {
  *info = 0;
  int nval = *n;
  int sqreval = *sqre;
  int smlsizval = *smlsiz;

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

  if (nval == 0)
    return;

  if (nval <= smlsizval + 1) {
    char uplo = 'U';
    int nm1 = nval - 1;
    int zero = 0;
    dlasdq_(&uplo, &sqreval, &nval, &nval, &nval, &zero, d, (double *)e, vt,
            ldvt, u, ldu, u, ldu, work, info);
    return;
  }

  int mid = nval / 2;
  int nl = mid;
  int nr = nval - nl - 1;

  if (nl < 1 || nr < 1) {
    char uplo = 'U';
    int nm1 = nval - 1;
    int zero = 0;
    dlasdq_(&uplo, &sqreval, &nval, &nval, &nval, &zero, d, (double *)e, vt,
            ldvt, u, ldu, u, ldu, work, info);
    return;
  }

  double alpha = d[mid];
  double beta = e[mid];

  dlasd0_(&nl, &sqreval, d, e, u, ldu, vt, ldvt, smlsiz, iwork, work, info);
  if (*info != 0)
    return;

  dlasd0_(&nr, &sqreval, &d[nl + 1], &e[nl + 1], &u[(nl + 1) * (*ldu)], ldu,
          &vt[(nl + 1) * (*ldvt)], ldvt, smlsiz, &iwork[nl + 1], &work[nl + 1],
          info);
  if (*info != 0)
    return;

  dlasd1_(&nl, &nr, &sqreval, d, &alpha, &beta, u, ldu, vt, ldvt, iwork,
          &iwork[nval], work, info);
}

/* dlasd0: no-underscore C alias for Fortran-convention dlasd0_ */
FBR_EXPORT void dlasd0(const int *n, const int *sqre, double *d, const double *e,
             double *u, const int *ldu, double *vt, const int *ldvt,
             const int *smlsiz, int *iwork, double *work, int *info) {
    dlasd0_(n, sqre, d, e, u, ldu, vt, ldvt, smlsiz, iwork, work, info);
}

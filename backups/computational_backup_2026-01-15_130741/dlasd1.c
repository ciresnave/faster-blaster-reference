/**
 * DLASD1 - Merge two subproblems in divide-and-conquer SVD (double precision)
 * Same algorithm as SLASD1 but with double precision arithmetic.
 */

#include <math.h>
#include <string.h>

extern void dlasd2_(const int *, const int *, const int *, int *, double *,
                    double *, double *, double *, double *, const int *,
                    double *, const int *, double *, double *, const int *,
                    double *, int *, int *, int *, int *, int *, int *, int *);
extern void dlasd3_(const int *, const int *, const int *, const int *,
                    double *, double *, const int *, double *, double *,
                    const int *, double *, double *, const int *, double *,
                    int *, int *, int *);
extern void dlamrg_(const int *, const int *, const double *, const int *,
                    const int *, int *);

LAPACK_KERNEL void dlasd1_(const int *nl, const int *nr, const int *sqre, double *d,
             double *alpha, double *beta, double *u, const int *ldu, double *vt,
             const int *ldvt, int *idxq, int *iwork, double *work, int *info) {
  *info = 0;
  int nlval = *nl;
  int nrval = *nr;
  int n = nlval + nrval + 1;
  int m = n + *sqre;

  if (nlval < 1) {
    *info = -1;
    return;
  }
  if (nrval < 1) {
    *info = -2;
    return;
  }
  if (*sqre < 0 || *sqre > 1) {
    *info = -3;
    return;
  }
  if (n == 0)
    return;

  d[nlval] = fabs(*alpha);

  int k = 0;
  double z[256];
  memset(z, 0, sizeof(z));

  dlasd2_(&nlval, &nrval, sqre, &k, d, z, alpha, beta, u, ldu, vt, ldvt, work,
          &work[m], &m, &work[2 * m], &iwork[0], &iwork[n], &iwork[2 * n],
          &iwork[3 * n], &iwork[4 * n], &iwork[5 * n], &iwork[6 * n], info);

  if (*info != 0 || k == 0)
    return;

  dlasd3_(&nlval, &nrval, sqre, &k, d, &work[0], &m, u, ldu, &work[m], vt, ldvt,
          &work[2 * m], &iwork[0], &iwork[n], info);

  if (*info != 0)
    return;

  int one = 1;
  dlamrg_(&k, &nrval, d, &one, &one, idxq);
}


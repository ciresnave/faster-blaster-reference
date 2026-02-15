/**
 * SLASD1 - Merge two subproblems in divide-and-conquer SVD
 *
 * Computes the SVD of the bidiagonal matrix formed by merging
 * the two subproblems. This is the "conquer" step.
 *
 * Algorithm:
 * 1. Form the secular equation
 * 2. Deflate any small singular values
 * 3. Solve the secular equation to get new singular values
 * 4. Compute singular vectors by back-transformation
 */

#include <math.h>
#include <string.h>

extern void slasd2_(const int *, const int *, const int *, int *, float *,
                    float *, float *, float *, float *, const int *, float *,
                    const int *, float *, float *, const int *, float *, int *,
                    int *, int *, int *, int *, int *, int *);
extern void slasd3_(const int *, const int *, const int *, const int *, float *,
                    float *, const int *, float *, float *, const int *,
                    float *, float *, const int *, float *, int *, int *,
                    int *);
extern void slamrg_(const int *, const int *, const float *, const int *,
                    const int *, int *);

LAPACK_KERNEL void slasd1_(const int *nl, const int *nr, const int *sqre, float *d,
             float *alpha, float *beta, float *u, const int *ldu, float *vt,
             const int *ldvt, int *idxq, int *iwork, float *work, int *info) {
  *info = 0;
  int nlval = *nl;
  int nrval = *nr;
  int n = nlval + nrval + 1;
  int m = n + *sqre;

  /* Validate input */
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

  /* Quick return */
  if (n == 0)
    return;

  /* Append the singular value from the middle to the array */
  d[nlval] = fabsf(*alpha);
  float alphasign = (*alpha >= 0.0f) ? 1.0f : -1.0f;

  /* Set up workspace pointers */
  int idxqc = 0;
  int coltyp = n;

  /* Deflate singular values and form secular equation */
  int k = 0;
  float z[256]; /* Workspace for z vector */
  memset(z, 0, sizeof(z));

  slasd2_(&nlval, &nrval, sqre, &k, d, z, alpha, beta, u, ldu, vt, ldvt, work,
          &work[m], &m, &work[2 * m], &iwork[0], &iwork[n], &iwork[2 * n],
          &iwork[3 * n], &iwork[4 * n], &iwork[5 * n], &iwork[6 * n], info);

  if (*info != 0 || k == 0)
    return;

  /* Solve the secular equation and compute singular vectors */
  slasd3_(&nlval, &nrval, sqre, &k, d, &work[0], &m, u, ldu, &work[m], vt, ldvt,
          &work[2 * m], &iwork[0], &iwork[n], info);

  if (*info != 0)
    return;

  /* Sort singular values into decreasing order */
  int one = 1;
  slamrg_(&k, &nrval, d, &one, &one, idxq);
}


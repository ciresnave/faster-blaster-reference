/* SLABRD: Reduce first NB rows/columns to bidiagonal form (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))

extern void slarfg_(const int *n, float *alpha, float *x, const int *incx,
                    float *tau);
extern void sgemv_(const char *trans, const int *m, const int *n,
                   const float *alpha, const float *a, const int *lda,
                   const float *x, const int *incx, const float *beta, float *y,
                   const int *incy);

LAPACK_KERNEL void slabrd_(const int *m, const int *n, const int *nb, float *a,
             const int *lda, float *d, float *e, float *tauq, float *taup,
             float *x, const int *ldx, float *y, const int *ldy) {
  /* SLABRD: Reduce first NB rows/columns of m-by-n matrix to bidiagonal form
   * Returns matrices X and Y for updating trailing submatrix
   */

  int mm = *m;
  int nn = *n;
  int nbb = *nb;
  int ldaa = *lda;
  int ldxx = *ldx;
  int ldyy = *ldy;

  if (mm <= 0 || nn <= 0 || nbb <= 0)
    return;

  float zero = 0.0f;
  float one = 1.0f;
  float neg_one = -1.0f;
  int inc = 1;

  // Reduce to bidiagonal form
  for (int i = 0; i < nbb; i++) {
    // Update A(i:m-1, i)
    int m_sub = mm - i;
    int n_sub = nn - i;

    if (i > 0) {
      // A(i:m-1, i) -= A(i:m-1, 0:i-1) * Y(i, 0:i-1)^T
      sgemv_("N", &m_sub, &i, &neg_one, &a[i + 0 * ldaa], &ldaa,
             &y[i + 0 * ldyy], &ldyy, &one, &a[i + i * ldaa], &inc);

      // A(i:m-1, i) -= X(i:m-1, 0:i-1) * A(0:i-1, i)
      sgemv_("N", &m_sub, &i, &neg_one, &x[i + 0 * ldxx], &ldxx,
             &a[0 + i * ldaa], &inc, &one, &a[i + i * ldaa], &inc);
    }

    // Generate Householder vector for column
    int m_house = m_sub - 1;
    if (m_house > 0) {
      slarfg_(&m_sub, &a[i + i * ldaa], &a[MIN(i + 1, mm - 1) + i * ldaa], &inc,
              &tauq[i]);
    } else {
      tauq[i] = 0.0f;
    }
    d[i] = a[i + i * ldaa];

    if (i < nn - 1) {
      a[i + i * ldaa] = 1.0f;

      // Compute Y(i+1:n-1, i)
      int n_gemv = n_sub - 1;
      sgemv_("T", &m_sub, &n_gemv, &one, &a[i + (i + 1) * ldaa], &ldaa,
             &a[i + i * ldaa], &inc, &zero, &y[(i + 1) + i * ldyy], &inc);

      // Update Y
      if (i > 0) {
        sgemv_("T", &m_sub, &i, &one, &a[i + 0 * ldaa], &ldaa, &a[i + i * ldaa],
               &inc, &zero, &y[0 + i * ldyy], &inc);
        sgemv_("N", &n_gemv, &i, &neg_one, &y[(i + 1) + 0 * ldyy], &ldyy,
               &y[0 + i * ldyy], &inc, &one, &y[(i + 1) + i * ldyy], &inc);

        sgemv_("T", &m_sub, &i, &one, &x[i + 0 * ldxx], &ldxx, &a[i + i * ldaa],
               &inc, &zero, &y[0 + i * ldyy], &inc);
        sgemv_("T", &i, &n_gemv, &neg_one, &a[0 + (i + 1) * ldaa], &ldaa,
               &y[0 + i * ldyy], &inc, &one, &y[(i + 1) + i * ldyy], &inc);
      }

      for (int j = 0; j < n_gemv; j++) {
        y[(i + 1 + j) + i * ldyy] *= tauq[i];
      }

      // Update A(i, i+1:n-1)
      sgemv_("N", &n_gemv, &(i + 1), &neg_one, &y[(i + 1) + 0 * ldyy], &ldyy,
             &a[i + 0 * ldaa], &ldaa, &one, &a[i + (i + 1) * ldaa], &ldaa);
      if (i > 0) {
        sgemv_("T", &i, &n_gemv, &neg_one, &a[0 + (i + 1) * ldaa], &ldaa,
               &x[i + 0 * ldxx], &ldxx, &one, &a[i + (i + 1) * ldaa], &ldaa);
      }

      // Generate Householder for row
      int n_house = n_gemv - 1;
      if (n_house > 0) {
        slarfg_(&n_gemv, &a[i + (i + 1) * ldaa],
                &a[i + MIN(i + 2, nn - 1) * ldaa], &ldaa, &taup[i]);
      } else {
        taup[i] = 0.0f;
      }
      e[i] = a[i + (i + 1) * ldaa];
      a[i + (i + 1) * ldaa] = 1.0f;

      // Compute X(i+1:m-1, i)
      sgemv_("N", &m_sub, &n_gemv, &one, &a[i + (i + 1) * ldaa], &ldaa,
             &a[i + (i + 1) * ldaa], &ldaa, &zero, &x[(i + 1) + i * ldxx],
             &inc);

      // Update X
      if (i > 0) {
        sgemv_("N", &m_sub, &i, &one, &y[(i + 1) + 0 * ldyy], &ldyy,
               &a[i + 0 * ldaa], &ldaa, &zero, &x[0 + i * ldxx], &inc);
        sgemv_("N", &m_sub, &i, &neg_one, &a[(i + 1) + 0 * ldaa], &ldaa,
               &x[0 + i * ldxx], &inc, &one, &x[(i + 1) + i * ldxx], &inc);
      }

      for (int j = 0; j < m_sub; j++) {
        x[(i + 1 + j) + i * ldxx] *= taup[i];
      }
    }
  }
}


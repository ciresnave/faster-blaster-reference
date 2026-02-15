/* DLABRD: Reduce first NB rows/columns to bidiagonal form (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))

extern void dlarfg_(const int *n, double *alpha, double *x, const int *incx,
                    double *tau);
extern void dgemv_(const char *trans, const int *m, const int *n,
                   const double *alpha, const double *a, const int *lda,
                   const double *x, const int *incx, const double *beta,
                   double *y, const int *incy);

LAPACK_KERNEL void dlabrd_(const int *m, const int *n, const int *nb, double *a,
             const int *lda, double *d, double *e, double *tauq, double *taup,
             double *x, const int *ldx, double *y, const int *ldy) {
  int mm = *m;
  int nn = *n;
  int nbb = *nb;
  int ldaa = *lda;
  int ldxx = *ldx;
  int ldyy = *ldy;

  if (mm <= 0 || nn <= 0 || nbb <= 0)
    return;

  double zero = 0.0;
  double one = 1.0;
  double neg_one = -1.0;
  int inc = 1;

  for (int i = 0; i < nbb; i++) {
    int m_sub = mm - i;
    int n_sub = nn - i;

    if (i > 0) {
      dgemv_("N", &m_sub, &i, &neg_one, &a[i + 0 * ldaa], &ldaa,
             &y[i + 0 * ldyy], &ldyy, &one, &a[i + i * ldaa], &inc);
      dgemv_("N", &m_sub, &i, &neg_one, &x[i + 0 * ldxx], &ldxx,
             &a[0 + i * ldaa], &inc, &one, &a[i + i * ldaa], &inc);
    }

    int m_house = m_sub - 1;
    if (m_house > 0) {
      dlarfg_(&m_sub, &a[i + i * ldaa], &a[MIN(i + 1, mm - 1) + i * ldaa], &inc,
              &tauq[i]);
    } else {
      tauq[i] = 0.0;
    }
    d[i] = a[i + i * ldaa];

    if (i < nn - 1) {
      a[i + i * ldaa] = 1.0;
      int n_gemv = n_sub - 1;

      dgemv_("T", &m_sub, &n_gemv, &one, &a[i + (i + 1) * ldaa], &ldaa,
             &a[i + i * ldaa], &inc, &zero, &y[(i + 1) + i * ldyy], &inc);

      if (i > 0) {
        dgemv_("T", &m_sub, &i, &one, &a[i + 0 * ldaa], &ldaa, &a[i + i * ldaa],
               &inc, &zero, &y[0 + i * ldyy], &inc);
        dgemv_("N", &n_gemv, &i, &neg_one, &y[(i + 1) + 0 * ldyy], &ldyy,
               &y[0 + i * ldyy], &inc, &one, &y[(i + 1) + i * ldyy], &inc);

        dgemv_("T", &m_sub, &i, &one, &x[i + 0 * ldxx], &ldxx, &a[i + i * ldaa],
               &inc, &zero, &y[0 + i * ldyy], &inc);
        dgemv_("T", &i, &n_gemv, &neg_one, &a[0 + (i + 1) * ldaa], &ldaa,
               &y[0 + i * ldyy], &inc, &one, &y[(i + 1) + i * ldyy], &inc);
      }

      for (int j = 0; j < n_gemv; j++) {
        y[(i + 1 + j) + i * ldyy] *= tauq[i];
      }

      dgemv_("N", &n_gemv, &(i + 1), &neg_one, &y[(i + 1) + 0 * ldyy], &ldyy,
             &a[i + 0 * ldaa], &ldaa, &one, &a[i + (i + 1) * ldaa], &ldaa);
      if (i > 0) {
        dgemv_("T", &i, &n_gemv, &neg_one, &a[0 + (i + 1) * ldaa], &ldaa,
               &x[i + 0 * ldxx], &ldxx, &one, &a[i + (i + 1) * ldaa], &ldaa);
      }

      int n_house = n_gemv - 1;
      if (n_house > 0) {
        dlarfg_(&n_gemv, &a[i + (i + 1) * ldaa],
                &a[i + MIN(i + 2, nn - 1) * ldaa], &ldaa, &taup[i]);
      } else {
        taup[i] = 0.0;
      }
      e[i] = a[i + (i + 1) * ldaa];
      a[i + (i + 1) * ldaa] = 1.0;

      dgemv_("N", &m_sub, &n_gemv, &one, &a[i + (i + 1) * ldaa], &ldaa,
             &a[i + (i + 1) * ldaa], &ldaa, &zero, &x[(i + 1) + i * ldxx],
             &inc);

      if (i > 0) {
        dgemv_("N", &m_sub, &i, &one, &y[(i + 1) + 0 * ldyy], &ldyy,
               &a[i + 0 * ldaa], &ldaa, &zero, &x[0 + i * ldxx], &inc);
        dgemv_("N", &m_sub, &i, &neg_one, &a[(i + 1) + 0 * ldaa], &ldaa,
               &x[0 + i * ldxx], &inc, &one, &x[(i + 1) + i * ldxx], &inc);
      }

      for (int j = 0; j < m_sub; j++) {
        x[(i + 1 + j) + i * ldxx] *= taup[i];
      }
    }
  }
}


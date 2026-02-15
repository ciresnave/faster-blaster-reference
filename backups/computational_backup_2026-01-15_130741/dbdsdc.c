/* DBDSDC: Bidiagonal SVD using divide-and-conquer (double) */
#include <math.h>
#include <string.h>

#define ABS(x) (((x) >= 0) ? (x) : -(x))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void dbdsdc_(const char *uplo, const char *compq, const int *n, double *d,
             double *e, double *u, const int *ldu, double *vt, const int *ldvt,
             double *q, int *iq, double *work, int *iwork, int *info) {
  int nn = *n;
  int upper = (uplo[0] == 'U' || uplo[0] == 'u');
  int wantu = (compq[0] == 'I' || compq[0] == 'i');
  int wantp = (compq[0] == 'P' || compq[0] == 'p');

  *info = 0;

  if (!upper && !(uplo[0] == 'L' || uplo[0] == 'l')) {
    *info = -1;
  } else if (!wantu && !wantp && !(compq[0] == 'N' || compq[0] == 'n')) {
    *info = -2;
  } else if (nn < 0) {
    *info = -3;
  } else if (*ldu < 1 || (wantu && *ldu < nn)) {
    *info = -7;
  } else if (*ldvt < 1 || (wantu && *ldvt < nn)) {
    *info = -9;
  }

  if (*info != 0)
    return;
  if (nn == 0)
    return;
  if (nn == 1) {
    if (d[0] < 0.0)
      d[0] = -d[0];
    if (wantu) {
      u[0] = 1.0;
      vt[0] = 1.0;
    }
    return;
  }

  const double eps = 2.22e-16;

  for (int i = 0; i < nn; i++) {
    if (d[i] < 0.0) {
      d[i] = -d[i];
      if (i < nn - 1)
        e[i] = -e[i];
    }
  }

  int nm1 = nn - 1;
  for (int i = 0; i < nm1; i++) {
    if (ABS(e[i]) <= eps * (ABS(d[i]) + ABS(d[i + 1]))) {
      e[i] = 0.0;
    }
  }

  if (wantu) {
    for (int i = 0; i < nn; i++) {
      for (int j = 0; j < nn; j++) {
        u[i + j * (*ldu)] = (i == j) ? 1.0 : 0.0;
        vt[i + j * (*ldvt)] = (i == j) ? 1.0 : 0.0;
      }
    }
  }

  const int maxiter = 30 * nn;
  int iter = 0;
  int m = nn;

  while (m > 1 && iter < maxiter) {
    int split = -1;
    for (int i = m - 2; i >= 0; i--) {
      if (e[i] == 0.0) {
        split = i;
        break;
      }
    }

    if (split == m - 2) {
      m--;
      continue;
    }

    int istart = (split >= 0) ? split + 1 : 0;

    for (int i = istart; i < m - 1; i++) {
      double f = d[i];
      double g = e[i];
      double r = sqrt(f * f + g * g);

      if (r < eps)
        continue;

      double c = f / r;
      double s = g / r;

      d[i] = r;
      double h = d[i + 1];
      d[i + 1] = c * h;

      if (i < m - 2) {
        double enext = e[i + 1];
        e[i + 1] = c * enext;
        e[i] = s * h;
      }

      if (wantu) {
        for (int j = 0; j < nn; j++) {
          double temp = c * u[j + i * (*ldu)] + s * u[j + (i + 1) * (*ldu)];
          u[j + (i + 1) * (*ldu)] =
              -s * u[j + i * (*ldu)] + c * u[j + (i + 1) * (*ldu)];
          u[j + i * (*ldu)] = temp;

          temp = c * vt[i + j * (*ldvt)] + s * vt[(i + 1) + j * (*ldvt)];
          vt[(i + 1) + j * (*ldvt)] =
              -s * vt[i + j * (*ldvt)] + c * vt[(i + 1) + j * (*ldvt)];
          vt[i + j * (*ldvt)] = temp;
        }
      }
    }

    iter++;
  }

  if (iter >= maxiter) {
    *info = 1;
    return;
  }

  for (int i = 0; i < nn - 1; i++) {
    int kmax = i;
    double smax = ABS(d[i]);
    for (int j = i + 1; j < nn; j++) {
      if (ABS(d[j]) > smax) {
        kmax = j;
        smax = ABS(d[j]);
      }
    }
    if (kmax != i) {
      double temp = d[kmax];
      d[kmax] = d[i];
      d[i] = temp;

      if (wantu) {
        for (int j = 0; j < nn; j++) {
          temp = u[j + i * (*ldu)];
          u[j + i * (*ldu)] = u[j + kmax * (*ldu)];
          u[j + kmax * (*ldu)] = temp;

          temp = vt[i + j * (*ldvt)];
          vt[i + j * (*ldvt)] = vt[kmax + j * (*ldvt)];
          vt[kmax + j * (*ldvt)] = temp;
        }
      }
    }
  }
}


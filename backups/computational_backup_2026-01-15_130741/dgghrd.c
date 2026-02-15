/* DGGHRD: Generalized Hessenberg reduction (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void dgghrd_(const char *compq, const char *compz, const int *n, const int *ilo,
             const int *ihi, double *a, const int *lda, double *b,
             const int *ldb, double *q, const int *ldq, double *z,
             const int *ldz, int *info) {
  int nn = *n;
  int iloo = *ilo - 1;
  int ihii = *ihi - 1;
  int ldaa = *lda;
  int ldbb = *ldb;
  int wantq = (compq[0] == 'V' || compq[0] == 'v' || compq[0] == 'I' ||
               compq[0] == 'i');
  int wantz = (compz[0] == 'V' || compz[0] == 'v' || compz[0] == 'I' ||
               compz[0] == 'i');

  *info = 0;

  if (nn < 0) {
    *info = -3;
  } else if (iloo < 0 || iloo >= nn) {
    *info = -4;
  } else if (ihii < iloo || ihii >= nn) {
    *info = -5;
  } else if (ldaa < MAX(1, nn)) {
    *info = -7;
  } else if (ldbb < MAX(1, nn)) {
    *info = -9;
  }

  if (*info != 0)
    return;
  if (nn == 0)
    return;

  if (compq[0] == 'I' || compq[0] == 'i') {
    for (int i = 0; i < nn; i++) {
      for (int j = 0; j < nn; j++) {
        q[i + j * (*ldq)] = (i == j) ? 1.0 : 0.0;
      }
    }
  }
  if (compz[0] == 'I' || compz[0] == 'i') {
    for (int i = 0; i < nn; i++) {
      for (int j = 0; j < nn; j++) {
        z[i + j * (*ldz)] = (i == j) ? 1.0 : 0.0;
      }
    }
  }

  for (int jcol = iloo; jcol < ihii; jcol++) {
    for (int jrow = ihii; jrow > jcol; jrow--) {
      if (b[jrow + jcol * ldbb] != 0.0) {
        double temp = b[jrow - 1 + jcol * ldbb];
        double r =
            sqrt(temp * temp + b[jrow + jcol * ldbb] * b[jrow + jcol * ldbb]);
        if (r != 0.0) {
          double c = temp / r;
          double s = b[jrow + jcol * ldbb] / r;

          b[jrow - 1 + jcol * ldbb] = r;
          b[jrow + jcol * ldbb] = 0.0;
          for (int j = jcol + 1; j < nn; j++) {
            temp = c * b[jrow - 1 + j * ldbb] + s * b[jrow + j * ldbb];
            b[jrow + j * ldbb] =
                -s * b[jrow - 1 + j * ldbb] + c * b[jrow + j * ldbb];
            b[jrow - 1 + j * ldbb] = temp;
          }

          for (int j = 0; j < nn; j++) {
            temp = c * a[jrow - 1 + j * ldaa] + s * a[jrow + j * ldaa];
            a[jrow + j * ldaa] =
                -s * a[jrow - 1 + j * ldaa] + c * a[jrow + j * ldaa];
            a[jrow - 1 + j * ldaa] = temp;
          }

          if (wantq) {
            for (int j = 0; j < nn; j++) {
              temp = c * q[j + (jrow - 1) * (*ldq)] + s * q[j + jrow * (*ldq)];
              q[j + jrow * (*ldq)] =
                  -s * q[j + (jrow - 1) * (*ldq)] + c * q[j + jrow * (*ldq)];
              q[j + (jrow - 1) * (*ldq)] = temp;
            }
          }
        }
      }
    }
  }
}


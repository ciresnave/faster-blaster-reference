/* DGECON: Estimate condition number of general matrix (double) */
#include <math.h>

#define ABS(x) (((x) >= 0) ? (x) : -(x))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void dgecon_(const char *norm, const int *n, const double *a, const int *lda,
             const double *anorm, double *rcond, double *work, int *iwork,
             int *info) {
  int nn = *n;
  int onenorm = (norm[0] == '1' || norm[0] == 'O' || norm[0] == 'o');
  int infnorm = (norm[0] == 'I' || norm[0] == 'i');

  *info = 0;
  *rcond = 0.0;

  if (!onenorm && !infnorm) {
    *info = -1;
  } else if (nn < 0) {
    *info = -2;
  } else if (*lda < MAX(1, nn)) {
    *info = -4;
  } else if (*anorm < 0.0) {
    *info = -5;
  }

  if (*info != 0)
    return;
  if (nn == 0) {
    *rcond = 1.0;
    return;
  }

  if (*anorm == 0.0)
    return;

  for (int i = 0; i < nn; i++) {
    work[i] = 1.0 / (double)nn;
  }

  double ainvnm = 0.0;
  const int maxiter = 5;

  for (int iter = 0; iter < maxiter; iter++) {
    for (int i = 0; i < nn; i++) {
      double sum = 0.0;
      for (int j = 0; j < nn; j++) {
        sum += a[j + i * (*lda)] * work[j];
      }
      work[nn + i] = sum;
    }

    int imax = 0;
    double ymax = 0.0;
    for (int i = 0; i < nn; i++) {
      double ay = ABS(work[nn + i]);
      if (ay > ymax) {
        ymax = ay;
        imax = i;
      }
    }

    for (int i = 0; i < nn; i++) {
      work[i] = (i == imax) ? 1.0 : 0.0;
    }

    for (int i = 0; i < nn; i++) {
      double sum = 0.0;
      for (int j = 0; j < nn; j++) {
        sum += a[i + j * (*lda)] * work[j];
      }
      work[nn + i] = sum;
    }

    double xnorm = 0.0;
    for (int i = 0; i < nn; i++) {
      xnorm += ABS(work[nn + i]);
    }

    ainvnm = MAX(ainvnm, xnorm);

    if (iter > 0 && xnorm <= ainvnm * 1.01)
      break;

    for (int i = 0; i < nn; i++) {
      work[i] = work[nn + i];
    }
  }

  if (ainvnm > 0.0) {
    *rcond = (1.0 / ainvnm) / (*anorm);
  }
}


/* SGECON: Estimate condition number of general matrix (single) */
#include <math.h>

#define ABS(x) (((x) >= 0) ? (x) : -(x))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void sgecon_(const char *norm, const int *n, const float *a, const int *lda,
             const float *anorm, float *rcond, float *work, int *iwork,
             int *info) {
  int nn = *n;
  int onenorm = (norm[0] == '1' || norm[0] == 'O' || norm[0] == 'o');
  int infnorm = (norm[0] == 'I' || norm[0] == 'i');

  *info = 0;
  *rcond = 0.0f;

  if (!onenorm && !infnorm) {
    *info = -1;
  } else if (nn < 0) {
    *info = -2;
  } else if (*lda < MAX(1, nn)) {
    *info = -4;
  } else if (*anorm < 0.0f) {
    *info = -5;
  }

  if (*info != 0)
    return;
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  if (*anorm == 0.0f)
    return;

  for (int i = 0; i < nn; i++) {
    work[i] = 1.0f / (float)nn;
  }

  float ainvnm = 0.0f;
  const int maxiter = 5;

  for (int iter = 0; iter < maxiter; iter++) {
    for (int i = 0; i < nn; i++) {
      float sum = 0.0f;
      for (int j = 0; j < nn; j++) {
        sum += a[j + i * (*lda)] * work[j];
      }
      work[nn + i] = sum;
    }

    int imax = 0;
    float ymax = 0.0f;
    for (int i = 0; i < nn; i++) {
      float ay = ABS(work[nn + i]);
      if (ay > ymax) {
        ymax = ay;
        imax = i;
      }
    }

    for (int i = 0; i < nn; i++) {
      work[i] = (i == imax) ? 1.0f : 0.0f;
    }

    for (int i = 0; i < nn; i++) {
      float sum = 0.0f;
      for (int j = 0; j < nn; j++) {
        sum += a[i + j * (*lda)] * work[j];
      }
      work[nn + i] = sum;
    }

    float xnorm = 0.0f;
    for (int i = 0; i < nn; i++) {
      xnorm += ABS(work[nn + i]);
    }

    ainvnm = MAX(ainvnm, xnorm);

    if (iter > 0 && xnorm <= ainvnm * 1.01f)
      break;

    for (int i = 0; i < nn; i++) {
      work[i] = work[nn + i];
    }
  }

  if (ainvnm > 0.0f) {
    *rcond = (1.0f / ainvnm) / (*anorm);
  }
}


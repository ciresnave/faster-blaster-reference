/* DGEBAL: Balance general matrix (double) */
#include <math.h>

#define ABS(x) (((x) >= 0) ? (x) : -(x))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void dgebal_(const char *job, const int *n, double *a, const int *lda, int *ilo,
             int *ihi, double *scale, int *info) {
  int nn = *n;
  int ldaa = *lda;
  int permute =
      (job[0] == 'P' || job[0] == 'p' || job[0] == 'B' || job[0] == 'b');
  int scale_mat =
      (job[0] == 'S' || job[0] == 's' || job[0] == 'B' || job[0] == 'b');

  *info = 0;

  if (!permute && !scale_mat && !(job[0] == 'N' || job[0] == 'n')) {
    *info = -1;
  } else if (nn < 0) {
    *info = -2;
  } else if (ldaa < MAX(1, nn)) {
    *info = -4;
  }

  if (*info != 0)
    return;
  if (nn == 0)
    return;

  *ilo = 0;
  *ihi = nn - 1;

  for (int i = 0; i < nn; i++) {
    scale[i] = 1.0;
  }

  if (!permute && !scale_mat)
    return;

  const double sclfac = 2.0;

  if (permute) {
    int k = 0;
    int l = nn - 1;

    for (int i = l; i >= 0; i--) {
      int nonzero = 0;
      for (int j = 0; j < nn; j++) {
        if (a[i + j * ldaa] != 0.0)
          nonzero++;
      }
      if (nonzero == 1) {
        scale[l] = (double)i;
        if (i != l) {
          for (int j = 0; j < nn; j++) {
            double temp = a[i + j * ldaa];
            a[i + j * ldaa] = a[l + j * ldaa];
            a[l + j * ldaa] = temp;
          }
          for (int j = 0; j < nn; j++) {
            double temp = a[j + i * ldaa];
            a[j + i * ldaa] = a[j + l * ldaa];
            a[j + l * ldaa] = temp;
          }
        }
        l--;
      }
    }

    *ilo = k;
    *ihi = l;
  }

  if (scale_mat && *ilo <= *ihi) {
    const int maxiter = 10;
    for (int iter = 0; iter < maxiter; iter++) {
      int noconv = 0;

      for (int i = *ilo; i <= *ihi; i++) {
        double c = 0.0;
        double r = 0.0;

        for (int j = *ilo; j <= *ihi; j++) {
          if (j != i) {
            c += ABS(a[j + i * ldaa]);
            r += ABS(a[i + j * ldaa]);
          }
        }

        if (c != 0.0 && r != 0.0) {
          double g = r / sclfac;
          double f = 1.0;
          double s = c + r;

          while (c < g) {
            f *= sclfac;
            c *= sclfac * sclfac;
          }

          g = r * sclfac;
          while (c >= g) {
            f /= sclfac;
            c /= sclfac * sclfac;
          }

          if ((c + r) / f < 0.95 * s) {
            noconv = 1;
            scale[i] *= f;

            for (int j = *ilo; j < nn; j++) {
              a[i + j * ldaa] *= f;
            }
            for (int j = 0; j <= *ihi; j++) {
              a[j + i * ldaa] /= f;
            }
          }
        }
      }

      if (!noconv)
        break;
    }
  }

  *ilo += 1;
  *ihi += 1;
}


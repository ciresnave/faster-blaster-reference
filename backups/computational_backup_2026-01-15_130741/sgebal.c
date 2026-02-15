/* SGEBAL: Balance general matrix (single) */
#include <math.h>

#define ABS(x) (((x) >= 0) ? (x) : -(x))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void sgebal_(const char *job, const int *n, float *a, const int *lda, int *ilo,
             int *ihi, float *scale, int *info) {
  /* SGEBAL: Balance matrix to improve eigenvalue conditioning
   * Permutes and/or scales rows and columns
   */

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
    scale[i] = 1.0f;
  }

  if (!permute && !scale_mat)
    return;

  const float factor = 2.0f;
  const float sclfac = 2.0f;

  // Permutation to isolate eigenvalues
  if (permute) {
    int k = 0;
    int l = nn - 1;

    // Find rows with single nonzero
    for (int i = l; i >= 0; i--) {
      int nonzero = 0;
      for (int j = 0; j < nn; j++) {
        if (a[i + j * ldaa] != 0.0f)
          nonzero++;
      }
      if (nonzero == 1) {
        scale[l] = (float)i;
        if (i != l) {
          for (int j = 0; j < nn; j++) {
            float temp = a[i + j * ldaa];
            a[i + j * ldaa] = a[l + j * ldaa];
            a[l + j * ldaa] = temp;
          }
          for (int j = 0; j < nn; j++) {
            float temp = a[j + i * ldaa];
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

  // Scaling to balance row and column norms
  if (scale_mat && *ilo <= *ihi) {
    const int maxiter = 10;
    for (int iter = 0; iter < maxiter; iter++) {
      int noconv = 0;

      for (int i = *ilo; i <= *ihi; i++) {
        float c = 0.0f;
        float r = 0.0f;

        for (int j = *ilo; j <= *ihi; j++) {
          if (j != i) {
            c += ABS(a[j + i * ldaa]);
            r += ABS(a[i + j * ldaa]);
          }
        }

        if (c != 0.0f && r != 0.0f) {
          float g = r / sclfac;
          float f = 1.0f;
          float s = c + r;

          while (c < g) {
            f *= sclfac;
            c *= sclfac * sclfac;
          }

          g = r * sclfac;
          while (c >= g) {
            f /= sclfac;
            c /= sclfac * sclfac;
          }

          if ((c + r) / f < 0.95f * s) {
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

  // Convert to Fortran 1-based indexing
  *ilo += 1;
  *ihi += 1;
}


/* cgebak - Reverse balancing transformation for complex eigenvectors */
#include "blas_complex.h"
#include <ctype.h>
LAPACK_AUX void cgebak_(char *job, char *side, int *n, int *ilo, int *ihi,
                           float *scale, int *m, float *v, int *ldv,
                           int *info) {
  int nn = *n, mm = *m, ldv_val = *ldv;
  int ilo_val = *ilo - 1, ihi_val = *ihi - 1;
  char job_type = toupper(*job);
  char side_type = toupper(*side);
  *info = 0;

  if (nn == 0 || mm == 0)
    return;

  int rightv = (side_type == 'R');

  if (job_type == 'N')
    return;

  // Scale eigenvectors
  if (job_type == 'S' || job_type == 'B') {
    if (rightv) {
      for (int i = ilo_val; i <= ihi_val; i++) {
        float s = scale[i];
        for (int j = 0; j < mm; j++) {
          int idx = 2 * (i + j * ldv_val);
          v[idx] *= s;
          v[idx + 1] *= s;
        }
      }
    } else {
      for (int i = ilo_val; i <= ihi_val; i++) {
        float s = 1.0f / scale[i];
        for (int j = 0; j < mm; j++) {
          int idx = 2 * (i + j * ldv_val);
          v[idx] *= s;
          v[idx + 1] *= s;
        }
      }
    }
  }

  if (job_type == 'S')
    return;

  // Reverse column permutations
  if (rightv) {
    for (int i = ilo_val - 1; i >= 0; i--) {
      int k = (int)scale[i] - 1;
      if (k != i) {
        for (int j = 0; j < mm; j++) {
          int idx1 = 2 * (i + j * ldv_val);
          int idx2 = 2 * (k + j * ldv_val);
          float tmp_re = v[idx1], tmp_im = v[idx1 + 1];
          v[idx1] = v[idx2];
          v[idx1 + 1] = v[idx2 + 1];
          v[idx2] = tmp_re;
          v[idx2 + 1] = tmp_im;
        }
      }
    }

    for (int i = ihi_val + 1; i < nn; i++) {
      int k = (int)scale[i] - 1;
      if (k != i) {
        for (int j = 0; j < mm; j++) {
          int idx1 = 2 * (i + j * ldv_val);
          int idx2 = 2 * (k + j * ldv_val);
          float tmp_re = v[idx1], tmp_im = v[idx1 + 1];
          v[idx1] = v[idx2];
          v[idx1 + 1] = v[idx2 + 1];
          v[idx2] = tmp_re;
          v[idx2 + 1] = tmp_im;
        }
      }
    }
  } else {
    for (int i = ihi_val + 1; i < nn; i++) {
      int k = (int)scale[i] - 1;
      if (k != i) {
        for (int j = 0; j < mm; j++) {
          int idx1 = 2 * (i + j * ldv_val);
          int idx2 = 2 * (k + j * ldv_val);
          float tmp_re = v[idx1], tmp_im = v[idx1 + 1];
          v[idx1] = v[idx2];
          v[idx1 + 1] = v[idx2 + 1];
          v[idx2] = tmp_re;
          v[idx2 + 1] = tmp_im;
        }
      }
    }

    for (int i = ilo_val - 1; i >= 0; i--) {
      int k = (int)scale[i] - 1;
      if (k != i) {
        for (int j = 0; j < mm; j++) {
          int idx1 = 2 * (i + j * ldv_val);
          int idx2 = 2 * (k + j * ldv_val);
          float tmp_re = v[idx1], tmp_im = v[idx1 + 1];
          v[idx1] = v[idx2];
          v[idx1 + 1] = v[idx2 + 1];
          v[idx2] = tmp_re;
          v[idx2 + 1] = tmp_im;
        }
      }
    }
  }
}




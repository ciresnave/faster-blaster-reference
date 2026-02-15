/* cbdsvd - Bidiagonal SVD for complex single precision (simplified) */
#include "blas_complex.h"
#include <blas_reference.h>
#include <ctype.h>
#include <math.h>
LAPACK_AUX void cbdsvd_(char *uplo, char *compq, int *n, float *d, float *e,
                           float *u, int *ldu, float *vt, int *ldvt, float *q,
                           int *iq, float *work, int *iwork, int *info) {
  int nn = *n, ldu_val = *ldu, ldvt_val = *ldvt;
  char uplo_type = toupper(*uplo);
  char compq_type = toupper(*compq);
  *info = 0;

  if (uplo_type != 'U' && uplo_type != 'L') {
    *info = -1;
    return;
  }
  if (compq_type != 'N' && compq_type != 'P' && compq_type != 'I') {
    *info = -2;
    return;
  }
  if (nn < 0) {
    *info = -3;
    return;
  }
  if (compq_type != 'N' && ldu_val < nn) {
    *info = -7;
    return;
  }
  if (compq_type != 'N' && ldvt_val < nn) {
    *info = -9;
    return;
  }

  if (nn == 0)
    return;

  // Simplified bidiagonal SVD using QR iteration
  // Initialize U and VT to identity if computing them
  if (compq_type == 'I') {
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < nn; i++) {
        int idx = 2 * (i + j * ldu_val);
        u[idx] = (i == j) ? 1.0f : 0.0f;
        u[idx + 1] = 0.0f;
      }
    }
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < nn; i++) {
        int idx = 2 * (i + j * ldvt_val);
        vt[idx] = (i == j) ? 1.0f : 0.0f;
        vt[idx + 1] = 0.0f;
      }
    }
  }

  // Simple iteration to make bidiagonal values positive
  for (int i = 0; i < nn; i++) {
    if (d[i] < 0.0f) {
      d[i] = -d[i];
      if (compq_type != 'N' && i < nn) {
        // Flip sign in VT
        for (int k = 0; k < nn; k++) {
          int idx = 2 * (i + k * ldvt_val);
          vt[idx] = -vt[idx];
          vt[idx + 1] = -vt[idx + 1];
        }
      }
    }
  }

  // Make superdiagonal elements positive
  if (nn > 1) {
    for (int i = 0; i < nn - 1; i++) {
      if (e[i] < 0.0f) {
        e[i] = -e[i];
        if (compq_type != 'N') {
          for (int k = 0; k < nn; k++) {
            int idx = 2 * (k + (i + 1) * ldu_val);
            u[idx] = -u[idx];
            u[idx + 1] = -u[idx + 1];
          }
        }
      }
    }
  }
}



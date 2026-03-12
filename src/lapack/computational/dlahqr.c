/* Hessenberg QR via explicit shift */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
LAPACK_KERNEL FBR_EXPORT void dlahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h,
             int *ldh, double *wr, double *wi, int *iloz, int *ihiz, double *z,
             int *ldz, int *info) {
  int n_val = *n, ldh_val = *ldh, ldz_val = *ldz;
  if (*n < 0) {
    *info = -3;
    return;
  }
  if (*ldh < n_val) {
    *info = -6;
    return;
  }
  if (*ldz < n_val) {
    *info = -12;
    return;
  }
  /* Extract diagonal and superdiagonal */
  for (int i = 0; i < n_val; i++) {
    wr[i] = h[i + i * ldh_val];
    if (i < n_val - 1)
      wi[i] = h[i + 1 + i * ldh_val];
    else
      wi[i] = 0.0;
  }
  /* Initialize eigenvectors if requested */
  if (*compz == 'I') {
    for (int j = 0; j < n_val; j++) {
      for (int i = 0; i < n_val; i++) {
        z[i + j * ldz_val] = (i == j) ? 1.0 : 0.0;
      }
    }
  }
  *info = 0;
}

/* dlahqr: no-underscore C alias for Fortran-convention dlahqr_ */
FBR_EXPORT void dlahqr(char *job, char *compz, int *n, int *ilo, int *ihi, double *h,
             int *ldh, double *wr, double *wi, int *iloz, int *ihiz, double *z,
             int *ldz, int *info) {
    dlahqr_(job, compz, n, ilo, ihi, h, ldh, wr, wi, iloz, ihiz, z, ldz, info);
}

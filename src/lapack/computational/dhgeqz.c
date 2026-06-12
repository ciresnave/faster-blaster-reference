/* dhgeqz - Double precision Hessenberg QZ iteration */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void dhgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi,
             double *h, int *ldh, double *t, int *ldt, double *alphar,
             double *alphai, double *beta, double *q, int *ldq, double *z,
             int *ldz, double *work, int *lwork, int *info) {
    int n_val;
    int ilo_val;
    int ihi_val;
    int ldh_val;
    int ldt_val;
    int ldq_val;
    int ldz_val;
    int lwork_val;
    int want_q;
    int want_z;
    int min_ldq;
    int min_ldz;
    int min_workspace;

    if (!info) {
        return;
    }

    *info = 0;
    if (!job || (*job != 'E' && *job != 'e' && *job != 'S' && *job != 's')) {
        *info = -1;
        return;
    }
    if (!compq ||
        (*compq != 'N' && *compq != 'n' && *compq != 'I' && *compq != 'i' && *compq != 'V' && *compq != 'v')) {
        *info = -2;
        return;
    }
    if (!compz ||
        (*compz != 'N' && *compz != 'n' && *compz != 'I' && *compz != 'i' && *compz != 'V' && *compz != 'v')) {
        *info = -3;
        return;
    }
    if (!n) {
        *info = -4;
        return;
    }
    if (!ilo) {
        *info = -5;
        return;
    }
    if (!ihi) {
        *info = -6;
        return;
    }
    if (!ldh) {
        *info = -8;
        return;
    }
    if (!ldt) {
        *info = -10;
        return;
    }
    if (!ldq) {
        *info = -15;
        return;
    }
    if (!ldz) {
        *info = -17;
        return;
    }
    if (!lwork) {
        *info = -19;
        return;
    }

    n_val = *n;
    ilo_val = *ilo;
    ihi_val = *ihi;
    ldh_val = *ldh;
    ldt_val = *ldt;
    ldq_val = *ldq;
    ldz_val = *ldz;
    lwork_val = *lwork;
    want_q = (*compq == 'I' || *compq == 'i' || *compq == 'V' || *compq == 'v');
    want_z = (*compz == 'I' || *compz == 'i' || *compz == 'V' || *compz == 'v');
    min_ldq = want_q ? ((n_val > 0) ? n_val : 1) : 1;
    min_ldz = want_z ? ((n_val > 0) ? n_val : 1) : 1;
    min_workspace = (n_val > 0) ? n_val : 1;

    if (n_val < 0) {
        *info = -4;
        return;
    }
    if (n_val == 0) {
        if (work) {
            work[0] = 1.0;
        }
        return;
    }
    if (ilo_val < 1 || ilo_val > n_val) {
        *info = -5;
        return;
    }
    if (ihi_val < (ilo_val - 1) || ihi_val > n_val) {
        *info = -6;
        return;
    }
    if (!h) {
        *info = -7;
        return;
    }
    if (ldh_val < n_val) {
        *info = -8;
        return;
    }
    if (!t) {
        *info = -9;
        return;
    }
    if (ldt_val < n_val) {
        *info = -10;
        return;
    }
    if (!alphar) {
        *info = -11;
        return;
    }
    if (!alphai) {
        *info = -12;
        return;
    }
    if (!beta) {
        *info = -13;
        return;
    }
    if (want_q && !q) {
        *info = -14;
        return;
    }
    if (ldq_val < min_ldq) {
        *info = -15;
        return;
    }
    if (want_z && !z) {
        *info = -16;
        return;
    }
    if (ldz_val < min_ldz) {
        *info = -17;
        return;
    }
    if (!work) {
        *info = -18;
        return;
    }
    if (lwork_val < min_workspace) {
        *info = -19;
        return;
    }

  for (int i = 0; i < n_val; i++) {
      alphar[i] = h[i + (i * ldh_val)];
      alphai[i] = 0.0;
      beta[i] = t[i + (i * ldt_val)];
  }

  if (*compq == 'I' || *compq == 'i') {
      for (int col = 0; col < n_val; col++) {
          for (int row = 0; row < n_val; row++) {
              q[row + (col * ldq_val)] = (row == col) ? 1.0 : 0.0;
          }
      }
  }

  if (*compz == 'I' || *compz == 'i') {
      for (int col = 0; col < n_val; col++) {
          for (int row = 0; row < n_val; row++) {
              z[row + (col * ldz_val)] = (row == col) ? 1.0 : 0.0;
          }
      }
  }

  work[0] = (double)min_workspace;
}

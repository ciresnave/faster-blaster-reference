/* Triangular H */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

extern void dlarft_ref(char direct, char storev, int n, int k, const double *v, int ldv, const double *tau, double *t,
                       int ldt);

LAPACK_KERNEL FBR_EXPORT void dlarft_(const char *direct, const char *storev, const int *n, const int *k,
                                      const double *v, const int *ldv, const double *tau, double *t, const int *ldt,
                                      int *info) {
    int n_val = *n;
    int k_val = *k;
    int ldv_val = *ldv;
    int ldt_val = *ldt;

    *info = 0;
    if (n_val < 0) {
        *info = -3;
    } else if (k_val < 0) {
        *info = -4;
    } else if (ldt_val < k_val) {
        *info = -8;
    } else if (ldv_val < n_val && storev[0] == 'C') {
        *info = -6;
    }

    if (*info != 0) {
        return;
    }

    dlarft_ref(*direct, *storev, n_val, k_val, v, ldv_val, tau, t, ldt_val);
}

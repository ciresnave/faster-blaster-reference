/* ztrord - Reorder complex Schur form using a selection callback. */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"

typedef int (*ztrord_select_t)(const double _Complex *);

extern void ztrexc_(const char *compq, const int *n, double _Complex *t, const int *ldt, double _Complex *q,
                    const int *ldq, int *ifst, int *ilst, int *info);

LAPACK_KERNEL FBR_EXPORT void ztrord_(const char *compq, ztrord_select_t select, const int *n, double _Complex *t,
                                      const int *ldt, double _Complex *q, const int *ldq, double _Complex *w, int *m,
                                      double *s, double *sep, double _Complex *work, const int *lwork, int *info) {
    int n_val;
    int ldt_val;
    int ldq_val;
    int ilst;

    (void)work;
    (void)lwork;

    if (!info) {
        return;
    }

    *info = 0;
    if (!m || !s || !sep) {
        return;
    }
    *m = 0;

    if (!compq || (*compq != 'N' && *compq != 'V')) {
        *info = -1;
        return;
    }
    if (!n) {
        *info = -4;
        return;
    }

    n_val = *n;
    if (n_val < 0) {
        *info = -4;
        return;
    }
    if (!t || !ldt) {
        *info = -6;
        return;
    }

    ldt_val = *ldt;
    if (ldt_val < n_val) {
        *info = -6;
        return;
    }
    if (*compq == 'V') {
        if (!q || !ldq) {
            *info = -8;
            return;
        }
        ldq_val = *ldq;
        if (ldq_val < n_val) {
            *info = -8;
            return;
        }
    }
    if (!w || !select) {
        return;
    }
    if (n_val == 0) {
        *s = 1.0;
        *sep = 1.0;
        return;
    }

    for (int i = 0; i < n_val; i++) {
        w[i] = t[i + (i * ldt_val)];
    }

    for (int i = 0; i < n_val; i++) {
        if (select(&w[i]) != 0) {
            (*m)++;
        }
    }

    ilst = 0;
    for (int ifst = 0; ifst < n_val; ifst++) {
        if (select(&w[ifst]) != 0) {
            if (ifst > ilst) {
                int ifst_fortran = ifst + 1;
                int ilst_fortran = ilst + 1;

                ztrexc_(compq, n, t, ldt, q, ldq, &ifst_fortran, &ilst_fortran, info);
                if (*info != 0) {
                    return;
                }
            }
            ilst++;
        }
    }

    for (int i = 0; i < n_val; i++) {
        w[i] = t[i + (i * ldt_val)];
    }
    *s = 1.0;
    *sep = 1.0;
}

/* ztrexc - Reorder complex Schur form by swapping diagonal elements */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void ztrexc_(const char *compq, const int *n, double _Complex *t, const int *ldt,
                                      double _Complex *q, const int *ldq, int *ifst, int *ilst, int *info) {
    *info = 0;
    int n_val = *n;
    int ldt_val = *ldt;
    int ldq_val = *ldq;
    int ifst_val = *ifst - 1;
    int ilst_val = *ilst - 1;

    if (compq[0] != 'N' && compq[0] != 'V') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (ldt_val < n_val) {
        *info = -4;
        return;
    }
    if (ldq_val < n_val && compq[0] == 'V') {
        *info = -6;
        return;
    }
    if (ifst_val < 0 || ifst_val >= n_val || ilst_val < 0 || ilst_val >= n_val) {
        *info = -7;
        return;
    }

    if (ifst_val == ilst_val) {
        return;
    }

    if (ifst_val < ilst_val) {
        for (int i = ifst_val; i < ilst_val; ++i) {
            int j = i + 1;
            double _Complex lower = t[j + (i * ldt_val)];
            double _Complex upper = t[i + (j * ldt_val)];
            double lower_mag = (__real__(lower) * __real__(lower)) + (__imag__(lower) * __imag__(lower));
            double upper_mag = (__real__(upper) * __real__(upper)) + (__imag__(upper) * __imag__(upper));

            if (lower_mag <= 1.0e-300 && upper_mag <= 1.0e-300) {
                double _Complex tmp = t[i + (i * ldt_val)];
                t[i + (i * ldt_val)] = t[j + (j * ldt_val)];
                t[j + (j * ldt_val)] = tmp;

                if (compq[0] == 'V') {
                    for (int row = 0; row < n_val; ++row) {
                        tmp = q[row + (i * ldq_val)];
                        q[row + (i * ldq_val)] = q[row + (j * ldq_val)];
                        q[row + (j * ldq_val)] = tmp;
                    }
                }
                continue;
            }

            for (int col = i; col < n_val; ++col) {
                double _Complex tmp = t[i + (col * ldt_val)];
                t[i + (col * ldt_val)] = t[j + (col * ldt_val)];
                t[j + (col * ldt_val)] = tmp;
            }
            for (int row = 0; row <= j; ++row) {
                double _Complex tmp = t[row + (i * ldt_val)];
                t[row + (i * ldt_val)] = t[row + (j * ldt_val)];
                t[row + (j * ldt_val)] = tmp;
            }
            if (compq[0] == 'V') {
                for (int row = 0; row < n_val; ++row) {
                    double _Complex tmp = q[row + (i * ldq_val)];
                    q[row + (i * ldq_val)] = q[row + (j * ldq_val)];
                    q[row + (j * ldq_val)] = tmp;
                }
            }
        }
    } else {
        for (int i = ifst_val - 1; i >= ilst_val; --i) {
            int j = i + 1;
            double _Complex lower = t[j + (i * ldt_val)];
            double _Complex upper = t[i + (j * ldt_val)];
            double lower_mag = (__real__(lower) * __real__(lower)) + (__imag__(lower) * __imag__(lower));
            double upper_mag = (__real__(upper) * __real__(upper)) + (__imag__(upper) * __imag__(upper));

            if (lower_mag <= 1.0e-300 && upper_mag <= 1.0e-300) {
                double _Complex tmp = t[i + (i * ldt_val)];
                t[i + (i * ldt_val)] = t[j + (j * ldt_val)];
                t[j + (j * ldt_val)] = tmp;

                if (compq[0] == 'V') {
                    for (int row = 0; row < n_val; ++row) {
                        tmp = q[row + (i * ldq_val)];
                        q[row + (i * ldq_val)] = q[row + (j * ldq_val)];
                        q[row + (j * ldq_val)] = tmp;
                    }
                }
                continue;
            }

            for (int col = i; col < n_val; ++col) {
                double _Complex tmp = t[i + (col * ldt_val)];
                t[i + (col * ldt_val)] = t[j + (col * ldt_val)];
                t[j + (col * ldt_val)] = tmp;
            }
            for (int row = 0; row <= j; ++row) {
                double _Complex tmp = t[row + (i * ldt_val)];
                t[row + (i * ldt_val)] = t[row + (j * ldt_val)];
                t[row + (j * ldt_val)] = tmp;
            }
            if (compq[0] == 'V') {
                for (int row = 0; row < n_val; ++row) {
                    double _Complex tmp = q[row + (i * ldq_val)];
                    q[row + (i * ldq_val)] = q[row + (j * ldq_val)];
                    q[row + (j * ldq_val)] = tmp;
                }
            }
        }
    }

    *ifst = ifst_val + 1;
    *ilst = ilst_val + 1;
}

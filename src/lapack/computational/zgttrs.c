#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

static double _Complex fb_conj_value(double _Complex value) {
    double _Complex result = value;
    __imag__(result) = -__imag__(result);
    return result;
}

/* ZGTTRS - Solve double complex general tridiagonal system */
LAPACK_KERNEL FBR_EXPORT void zgttrs_(const char *trans, const int *n, const int *nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2,
    const int *ipiv, double _Complex *B, const int *ldb, int *info) {
    int notrans;
    int conjtrans;
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;

    if (trans[0] != 'N' && trans[0] != 'n' && trans[0] != 'T' && trans[0] != 't' && trans[0] != 'C' &&
        trans[0] != 'c') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (nrhs_val < 0) {
        *info = -3;
        return;
    }
    if (ldb_val < 1 || (n_val > 0 && ldb_val < n_val)) {
        *info = -10;
        return;
    }
    if (n_val == 0 || nrhs_val == 0) {
        return;
    }

    notrans = (trans[0] == 'N' || trans[0] == 'n');
    conjtrans = (trans[0] == 'C' || trans[0] == 'c');

    if (notrans) {
        for (int i = 0; i < n_val; i++) {
            int piv = ipiv[i] - 1;
            if (piv != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    double _Complex tmp = B[i + j * ldb_val];
                    B[i + j * ldb_val] = B[piv + j * ldb_val];
                    B[piv + j * ldb_val] = tmp;
                }
            }
        }

        for (int i = 0; i < n_val - 1; i++) {
            for (int j = 0; j < nrhs_val; j++) {
                double br_re = __real__(B[i + j * ldb_val]), br_im = __imag__(B[i + j * ldb_val]);
                double dl_re = __real__(dl[i]), dl_im = __imag__(dl[i]);
                __real__(B[i + 1 + j * ldb_val]) -= dl_re * br_re - dl_im * br_im;
                __imag__(B[i + 1 + j * ldb_val]) -= dl_re * br_im + dl_im * br_re;
            }
        }

        for (int j = 0; j < nrhs_val; j++) {
            {
                double d_re = __real__(d[n_val - 1]), d_im = __imag__(d[n_val - 1]);
                double denom = d_re * d_re + d_im * d_im;
                double b_re = __real__(B[n_val - 1 + j * ldb_val]);
                double b_im = __imag__(B[n_val - 1 + j * ldb_val]);
                __real__(B[n_val - 1 + j * ldb_val]) = (b_re * d_re + b_im * d_im) / denom;
                __imag__(B[n_val - 1 + j * ldb_val]) = (b_im * d_re - b_re * d_im) / denom;
            }
            if (n_val > 1) {
                double b_re = __real__(B[n_val - 2 + j * ldb_val]) -
                              (__real__(du[n_val - 2]) * __real__(B[n_val - 1 + j * ldb_val]) -
                               __imag__(du[n_val - 2]) * __imag__(B[n_val - 1 + j * ldb_val]));
                double b_im = __imag__(B[n_val - 2 + j * ldb_val]) -
                              (__real__(du[n_val - 2]) * __imag__(B[n_val - 1 + j * ldb_val]) +
                               __imag__(du[n_val - 2]) * __real__(B[n_val - 1 + j * ldb_val]));
                double d_re = __real__(d[n_val - 2]), d_im = __imag__(d[n_val - 2]);
                double denom = d_re * d_re + d_im * d_im;
                __real__(B[n_val - 2 + j * ldb_val]) = (b_re * d_re + b_im * d_im) / denom;
                __imag__(B[n_val - 2 + j * ldb_val]) = (b_im * d_re - b_re * d_im) / denom;
            }
            for (int i = n_val - 3; i >= 0; i--) {
                double bx_re = __real__(B[i + 1 + j * ldb_val]), bx_im = __imag__(B[i + 1 + j * ldb_val]);
                double by_re = __real__(B[i + 2 + j * ldb_val]), by_im = __imag__(B[i + 2 + j * ldb_val]);
                double b_re = __real__(B[i + j * ldb_val]) - (__real__(du[i]) * bx_re - __imag__(du[i]) * bx_im) -
                              (__real__(du2[i]) * by_re - __imag__(du2[i]) * by_im);
                double b_im = __imag__(B[i + j * ldb_val]) - (__real__(du[i]) * bx_im + __imag__(du[i]) * bx_re) -
                              (__real__(du2[i]) * by_im + __imag__(du2[i]) * by_re);
                double d_re = __real__(d[i]), d_im = __imag__(d[i]);
                double denom = d_re * d_re + d_im * d_im;
                __real__(B[i + j * ldb_val]) = (b_re * d_re + b_im * d_im) / denom;
                __imag__(B[i + j * ldb_val]) = (b_im * d_re - b_re * d_im) / denom;
            }
        }
    } else {
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *rhs = B + (long)j * ldb_val;

            rhs[0] /= conjtrans ? fb_conj_value(d[0]) : d[0];
            if (n_val > 1) {
                double _Complex op_du = conjtrans ? fb_conj_value(du[0]) : du[0];
                double _Complex op_d = conjtrans ? fb_conj_value(d[1]) : d[1];
                rhs[1] = (rhs[1] - op_du * rhs[0]) / op_d;
            }
            for (int i = 2; i < n_val; i++) {
                double _Complex op_du = conjtrans ? fb_conj_value(du[i - 1]) : du[i - 1];
                double _Complex op_du2 = conjtrans ? fb_conj_value(du2[i - 2]) : du2[i - 2];
                double _Complex op_d = conjtrans ? fb_conj_value(d[i]) : d[i];
                rhs[i] = (rhs[i] - op_du * rhs[i - 1] - op_du2 * rhs[i - 2]) / op_d;
            }

            for (int i = n_val - 2; i >= 0; i--) {
                double _Complex op_dl = conjtrans ? fb_conj_value(dl[i]) : dl[i];
                rhs[i] -= op_dl * rhs[i + 1];
            }
        }

        for (int i = n_val - 1; i >= 0; i--) {
            int piv = ipiv[i] - 1;
            if (piv != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    double _Complex tmp = B[i + j * ldb_val];
                    B[i + j * ldb_val] = B[piv + j * ldb_val];
                    B[piv + j * ldb_val] = tmp;
                }
            }
        }
    }
}


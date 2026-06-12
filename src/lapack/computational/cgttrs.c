#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

static float _Complex fb_conjf_value(float _Complex value) {
    float _Complex result = value;
    __imag__(result) = -__imag__(result);
    return result;
}

/* CGTTRS - Solve complex general tridiagonal system using LU factorization from CGTTRF */
LAPACK_KERNEL FBR_EXPORT void cgttrs_(const char *trans, const int *n, const int *nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2,
    const int *ipiv, float _Complex *B, const int *ldb, int *info) {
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
        /* Apply permutations */
        for (int i = 0; i < n_val; i++) {
            int piv = ipiv[i] - 1;
            if (piv != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    float _Complex tmp = B[i + j * ldb_val];
                    B[i + j * ldb_val] = B[piv + j * ldb_val];
                    B[piv + j * ldb_val] = tmp;
                }
            }
        }

        /* Forward substitution L*y = b */
        for (int i = 0; i < n_val - 1; i++) {
            for (int j = 0; j < nrhs_val; j++) {
                float br_re = __real__(B[i + j * ldb_val]), br_im = __imag__(B[i + j * ldb_val]);
                float dl_re = __real__(dl[i]), dl_im = __imag__(dl[i]);
                __real__(B[i + 1 + j * ldb_val]) -= dl_re * br_re - dl_im * br_im;
                __imag__(B[i + 1 + j * ldb_val]) -= dl_re * br_im + dl_im * br_re;
            }
        }

        /* Back substitution U*x = y (D diagonal, du superdiag, du2 second superdiag) */
        for (int j = 0; j < nrhs_val; j++) {
            /* Divide last row by d[n-1] */
            {
                float d_re = __real__(d[n_val - 1]), d_im = __imag__(d[n_val - 1]);
                float denom = d_re * d_re + d_im * d_im;
                float b_re = __real__(B[n_val - 1 + j * ldb_val]);
                float b_im = __imag__(B[n_val - 1 + j * ldb_val]);
                __real__(B[n_val - 1 + j * ldb_val]) = (b_re * d_re + b_im * d_im) / denom;
                __imag__(B[n_val - 1 + j * ldb_val]) = (b_im * d_re - b_re * d_im) / denom;
            }
            if (n_val > 1) {
                /* Row n-2 uses du[n-2] */
                float b_re = __real__(B[n_val - 2 + j * ldb_val]) -
                             (__real__(du[n_val - 2]) * __real__(B[n_val - 1 + j * ldb_val]) -
                              __imag__(du[n_val - 2]) * __imag__(B[n_val - 1 + j * ldb_val]));
                float b_im = __imag__(B[n_val - 2 + j * ldb_val]) -
                             (__real__(du[n_val - 2]) * __imag__(B[n_val - 1 + j * ldb_val]) +
                              __imag__(du[n_val - 2]) * __real__(B[n_val - 1 + j * ldb_val]));
                float d_re = __real__(d[n_val - 2]), d_im = __imag__(d[n_val - 2]);
                float denom = d_re * d_re + d_im * d_im;
                __real__(B[n_val - 2 + j * ldb_val]) = (b_re * d_re + b_im * d_im) / denom;
                __imag__(B[n_val - 2 + j * ldb_val]) = (b_im * d_re - b_re * d_im) / denom;
            }
            for (int i = n_val - 3; i >= 0; i--) {
                float bx_re = __real__(B[i + 1 + j * ldb_val]), bx_im = __imag__(B[i + 1 + j * ldb_val]);
                float by_re = __real__(B[i + 2 + j * ldb_val]), by_im = __imag__(B[i + 2 + j * ldb_val]);
                float b_re = __real__(B[i + j * ldb_val]) - (__real__(du[i]) * bx_re - __imag__(du[i]) * bx_im) -
                             (__real__(du2[i]) * by_re - __imag__(du2[i]) * by_im);
                float b_im = __imag__(B[i + j * ldb_val]) - (__real__(du[i]) * bx_im + __imag__(du[i]) * bx_re) -
                             (__real__(du2[i]) * by_im + __imag__(du2[i]) * by_re);
                float d_re = __real__(d[i]), d_im = __imag__(d[i]);
                float denom = d_re * d_re + d_im * d_im;
                __real__(B[i + j * ldb_val]) = (b_re * d_re + b_im * d_im) / denom;
                __imag__(B[i + j * ldb_val]) = (b_im * d_re - b_re * d_im) / denom;
            }
        }
    } else {
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *rhs = B + (long)j * ldb_val;

            rhs[0] /= conjtrans ? fb_conjf_value(d[0]) : d[0];
            if (n_val > 1) {
                float _Complex op_du = conjtrans ? fb_conjf_value(du[0]) : du[0];
                float _Complex op_d = conjtrans ? fb_conjf_value(d[1]) : d[1];
                rhs[1] = (rhs[1] - op_du * rhs[0]) / op_d;
            }
            for (int i = 2; i < n_val; i++) {
                float _Complex op_du = conjtrans ? fb_conjf_value(du[i - 1]) : du[i - 1];
                float _Complex op_du2 = conjtrans ? fb_conjf_value(du2[i - 2]) : du2[i - 2];
                float _Complex op_d = conjtrans ? fb_conjf_value(d[i]) : d[i];
                rhs[i] = (rhs[i] - op_du * rhs[i - 1] - op_du2 * rhs[i - 2]) / op_d;
            }

            for (int i = n_val - 2; i >= 0; i--) {
                float _Complex op_dl = conjtrans ? fb_conjf_value(dl[i]) : dl[i];
                rhs[i] -= op_dl * rhs[i + 1];
            }
        }

        for (int i = n_val - 1; i >= 0; i--) {
            int piv = ipiv[i] - 1;
            if (piv != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    float _Complex tmp = B[i + j * ldb_val];
                    B[i + j * ldb_val] = B[piv + j * ldb_val];
                    B[piv + j * ldb_val] = tmp;
                }
            }
        }
    }
}


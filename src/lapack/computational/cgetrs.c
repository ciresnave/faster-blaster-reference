#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CGETRS - Solve AX=B, A^T*X=B, or A^H*X=B using CGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void cgetrs_(const char *trans, int *n, int *nrhs,
    const float _Complex *a, int *lda, const int *ipiv,
    float _Complex *b, int *ldb, int *info) {
    int n_val;
    int nrhs_val;
    int lda_val;
    int ldb_val;
    int notrans;
    int transpose;
    int conjugate;

    if (!trans || !n || !nrhs || !lda || !ldb || !info) {
        return;
    }

    n_val = *n;
    nrhs_val = *nrhs;
    lda_val = *lda;
    ldb_val = *ldb;
    *info = 0;
    notrans = (trans[0] == 'N' || trans[0] == 'n');
    transpose = (trans[0] == 'T' || trans[0] == 't');
    conjugate = (trans[0] == 'C' || trans[0] == 'c');
    if (!(notrans || transpose || conjugate)) {
        *info = -1;
        return;
    }
    if (n_val < 0) { *info = -2; return; }
    if (nrhs_val < 0) { *info = -3; return; }
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -5;
        return;
    }
    if (ldb_val < ((n_val > 0) ? n_val : 1)) {
        *info = -8;
        return;
    }
    if (n_val == 0 || nrhs_val == 0) return;
    if (!a || !ipiv || !b)
        return;

    if (notrans) {
        /* Apply row permutations P*B */
        for (int i = 0; i < n_val; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    float _Complex tmp = b[i + j*ldb_val];
                    b[i + j*ldb_val] = b[ip + j*ldb_val];
                    b[ip + j*ldb_val] = tmp;
                }
            }
        }
        /* Solve L*Y = P*B (forward substitution, unit lower triangular) */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &b[j*ldb_val];
            for (int i = 1; i < n_val; i++) {
                float _Complex sum_r = 0.0f, sum_i_val = 0.0f;
                for (int k = 0; k < i; k++) {
                    float lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
                    float xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(sum_r) += lr*xr - li*xi;
                    __imag__(sum_r) += lr*xi + li*xr;
                }
                __real__(bj[i]) -= __real__(sum_r);
                __imag__(bj[i]) -= __imag__(sum_r);
            }
        }
        /* Solve U*X = Y (backward substitution) */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &b[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    float ur = __real__(a[i + k*lda_val]), ui = __imag__(a[i + k*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                /* Divide by U[i,i] */
                float dr = __real__(a[i + i*lda_val]), di = __imag__(a[i + i*lda_val]);
                float denom = dr*dr + di*di;
                __real__(bj[i]) = (xr*dr + xi*di) / denom;
                __imag__(bj[i]) = (xi*dr - xr*di) / denom;
            }
        }
    } else {
        /* Transpose or conjugate transpose: solve (A^T or A^H)*X = B */
        /* Solve U^T*Y = B (or U^H*Y = B) */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &b[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    float ur, ui;
                    if (conjugate) {
                        ur =  __real__(a[k + i*lda_val]);
                        ui = -__imag__(a[k + i*lda_val]);
                    } else {
                        ur = __real__(a[k + i*lda_val]);
                        ui = __imag__(a[k + i*lda_val]);
                    }
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                float dr = __real__(a[i + i*lda_val]), di = __imag__(a[i + i*lda_val]);
                if (conjugate) di = -di;
                float denom = dr*dr + di*di;
                __real__(bj[i]) = (xr*dr + xi*di) / denom;
                __imag__(bj[i]) = (xi*dr - xr*di) / denom;
            }
        }
        /* Solve L^T*X = Y (or L^H*X = Y) (backward substitution, unit lower triangular) */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &b[j*ldb_val];
            for (int i = n_val-2; i >= 0; i--) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    float lr, li;
                    if (conjugate) {
                        lr =  __real__(a[k + i*lda_val]);
                        li = -__imag__(a[k + i*lda_val]);
                    } else {
                        lr = __real__(a[k + i*lda_val]);
                        li = __imag__(a[k + i*lda_val]);
                    }
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                __real__(bj[i]) = xr;
                __imag__(bj[i]) = xi;
            }
        }
        /* Apply inverse permutation P^T */
        for (int i = n_val-1; i >= 0; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    float _Complex tmp = b[i + j*ldb_val];
                    b[i + j*ldb_val] = b[ip + j*ldb_val];
                    b[ip + j*ldb_val] = tmp;
                }
            }
        }
    }
}

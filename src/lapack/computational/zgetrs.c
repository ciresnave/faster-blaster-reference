#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZGETRS - Solve AX=B, A^T*X=B, or A^H*X=B using ZGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void zgetrs_(const char *trans, int *n, int *nrhs,
    const double _Complex *a, int *lda, const int *ipiv,
    double _Complex *b, int *ldb, int *info) {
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
        for (int i = 0; i < n_val; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    double _Complex tmp = b[i + j*ldb_val];
                    b[i + j*ldb_val] = b[ip + j*ldb_val];
                    b[ip + j*ldb_val] = tmp;
                }
            }
        }
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int i = 1; i < n_val; i++) {
                double sr = 0.0, si = 0.0;
                for (int k = 0; k < i; k++) {
                    double lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
                    double xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    sr += lr*xr - li*xi;
                    si += lr*xi + li*xr;
                }
                __real__(bj[i]) -= sr;
                __imag__(bj[i]) -= si;
            }
        }
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    double ur = __real__(a[i + k*lda_val]), ui = __imag__(a[i + k*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                double dr = __real__(a[i + i*lda_val]), di = __imag__(a[i + i*lda_val]);
                double denom = dr*dr + di*di;
                __real__(bj[i]) = (xr*dr + xi*di) / denom;
                __imag__(bj[i]) = (xi*dr - xr*di) / denom;
            }
        }
    } else {
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    double ur, ui;
                    if (conjugate) { ur = __real__(a[k + i*lda_val]); ui = -__imag__(a[k + i*lda_val]); }
                    else           { ur = __real__(a[k + i*lda_val]); ui =  __imag__(a[k + i*lda_val]); }
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                double dr = __real__(a[i + i*lda_val]), di = __imag__(a[i + i*lda_val]);
                if (conjugate) di = -di;
                double denom = dr*dr + di*di;
                __real__(bj[i]) = (xr*dr + xi*di) / denom;
                __imag__(bj[i]) = (xi*dr - xr*di) / denom;
            }
        }
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int i = n_val-2; i >= 0; i--) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    double lr, li;
                    if (conjugate) { lr = __real__(a[k + i*lda_val]); li = -__imag__(a[k + i*lda_val]); }
                    else           { lr = __real__(a[k + i*lda_val]); li =  __imag__(a[k + i*lda_val]); }
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                __real__(bj[i]) = xr;
                __imag__(bj[i]) = xi;
            }
        }
        for (int i = n_val-1; i >= 0; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    double _Complex tmp = b[i + j*ldb_val];
                    b[i + j*ldb_val] = b[ip + j*ldb_val];
                    b[ip + j*ldb_val] = tmp;
                }
            }
        }
    }
}

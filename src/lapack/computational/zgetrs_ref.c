#include <stddef.h>
#include <fbr_export.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"

/**
 * ZGETRS - Solve linear system using LU factorization (complex double precision)
 *
 * Solves A*X = B or A^H*X = B using LU factorization from ZGETRF.
 * Row-major storage: element (row, col) at a[row*lda + col].
 */
FBR_EXPORT int zgetrs_ref(char trans, int n, int nrhs, const double _Complex *a, int lda,
               const int *ipiv, double _Complex *b, int ldb) {

    if (n < 0 || nrhs < 0 || lda < (n > 1 ? n : 1) || ldb < (n > 1 ? n : 1)) {
        return 1;
    }

    if (n == 0 || nrhs == 0) { return 0; }

    if (trans == 'N') {
        /* Solve A*X = B */

        /* Apply row permutation P */
        for (int i = 0; i < n; i++) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i) * ((long)ldb) + ((long)j);
                    long idx_p = ((long)pivot) * ((long)ldb) + ((long)j);
                    double _Complex tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }

        /* Forward substitution: Solve L*Y = B */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 1; i < n; i++) {
                double _Complex sum = b[((long)i) * ((long)ldb) + ((long)j)];
                for (int k = 0; k < i; k++) {
                    long idx_ik = ((long)i) * ((long)lda) + ((long)k);  /* a[i,k] = L[i,k] */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);
                    double aik_re = (__real__ a[idx_ik]);
                    double aik_im = (__imag__ a[idx_ik]);
                    double bkj_re = (__real__ b[idx_kj]);
                    double bkj_im = (__imag__ b[idx_kj]);
                    (__real__ sum) -= (aik_re * bkj_re) - (aik_im * bkj_im);
                    (__imag__ sum) -= (aik_re * bkj_im) + (aik_im * bkj_re);
                }
                b[((long)i) * ((long)ldb) + ((long)j)] = sum;
            }
        }

        /* Back substitution: Solve U*X = Y */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double _Complex sum = b[((long)i) * ((long)ldb) + ((long)j)];
                long idx_diag = ((long)i) * ((long)lda) + ((long)i);
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = ((long)i) * ((long)lda) + ((long)k);  /* a[i,k] = U[i,k] */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);
                    double aik_re = (__real__ a[idx_ik]);
                    double aik_im = (__imag__ a[idx_ik]);
                    double bkj_re = (__real__ b[idx_kj]);
                    double bkj_im = (__imag__ b[idx_kj]);
                    (__real__ sum) -= (aik_re * bkj_re) - (aik_im * bkj_im);
                    (__imag__ sum) -= (aik_re * bkj_im) + (aik_im * bkj_re);
                }
                double diag_re = (__real__ a[idx_diag]);
                double diag_im = (__imag__ a[idx_diag]);
                double sum_re = (__real__ sum);
                double sum_im = (__imag__ sum);
                double inv_re, inv_im;
                if (fabs(diag_re) >= fabs(diag_im)) {
                    double t = diag_im / diag_re;
                    double s = 1.0 / (diag_re * (1.0 + t * t));
                    inv_re =  s;
                    inv_im = -t * s;
                } else {
                    double t = diag_re / diag_im;
                    double s = 1.0 / (diag_im * (1.0 + t * t));
                    inv_re =  t * s;
                    inv_im = -s;
                }
                (__real__ b[((long)i) * ((long)ldb) + ((long)j)]) = sum_re * inv_re - sum_im * inv_im;
                (__imag__ b[((long)i) * ((long)ldb) + ((long)j)]) = sum_re * inv_im + sum_im * inv_re;
            }
        }

    } else if (trans == 'C') {
        /* Solve A^H*X = B */

        /* Forward substitution: Solve U^H*Y = B */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                double _Complex sum = b[((long)i) * ((long)ldb) + ((long)j)];
                for (int k = 0; k < i; k++) {
                    /* U^H[i][k] = conj(U[k][i]) = conj(a[k*lda+i]) */
                    long idx_ki = ((long)k) * ((long)lda) + ((long)i);
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);
                    double aki_re =  (__real__ a[idx_ki]);
                    double aki_im = -(__imag__ a[idx_ki]);  /* conjugate */
                    double bkj_re = (__real__ b[idx_kj]);
                    double bkj_im = (__imag__ b[idx_kj]);
                    (__real__ sum) -= (aki_re * bkj_re) - (aki_im * bkj_im);
                    (__imag__ sum) -= (aki_re * bkj_im) + (aki_im * bkj_re);
                }
                long idx_diag = ((long)i) * ((long)lda) + ((long)i);
                double diag_re =  (__real__ a[idx_diag]);
                double diag_im = -(__imag__ a[idx_diag]);  /* conjugate */
                double sum_re = (__real__ sum);
                double sum_im = (__imag__ sum);
                double inv_re, inv_im;
                if (fabs(diag_re) >= fabs(diag_im)) {
                    double t = diag_im / diag_re;
                    double s = 1.0 / (diag_re * (1.0 + t * t));
                    inv_re =  s;
                    inv_im = -t * s;
                } else {
                    double t = diag_re / diag_im;
                    double s = 1.0 / (diag_im * (1.0 + t * t));
                    inv_re =  t * s;
                    inv_im = -s;
                }
                (__real__ b[((long)i) * ((long)ldb) + ((long)j)]) = sum_re * inv_re - sum_im * inv_im;
                (__imag__ b[((long)i) * ((long)ldb) + ((long)j)]) = sum_re * inv_im + sum_im * inv_re;
            }
        }

        /* Back substitution: Solve L^H*X = Y */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 1; i--) {
                double _Complex sum = b[((long)i) * ((long)ldb) + ((long)j)];
                for (int k = i + 1; k < n; k++) {
                    /* L^H[i][k] = conj(L[k][i]) = conj(a[k*lda+i]) */
                    long idx_ki = ((long)k) * ((long)lda) + ((long)i);
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);
                    double aki_re =  (__real__ a[idx_ki]);
                    double aki_im = -(__imag__ a[idx_ki]);  /* conjugate */
                    double bkj_re = (__real__ b[idx_kj]);
                    double bkj_im = (__imag__ b[idx_kj]);
                    (__real__ sum) -= (aki_re * bkj_re) - (aki_im * bkj_im);
                    (__imag__ sum) -= (aki_re * bkj_im) + (aki_im * bkj_re);
                }
                b[((long)i) * ((long)ldb) + ((long)j)] = sum;
            }
        }

        /* Apply inverse permutation P^T */
        for (int i = n - 1; i >= 0; i--) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i) * ((long)ldb) + ((long)j);
                    long idx_p = ((long)pivot) * ((long)ldb) + ((long)j);
                    double _Complex tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
    }

    return 0;
}

#include <stddef.h>
#include <fbr_export.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"

/**
 * CGETRS - Solve linear system using LU factorization (complex single precision)
 *
 * Solves A*X = B or A^H*X = B using LU factorization from CGETRF.
 * Row-major storage: element (row, col) at a[row*lda + col].
 */
FBR_EXPORT int cgetrs_ref(char trans, int n, int nrhs, const float _Complex *a, int lda,
               const int *ipiv, float _Complex *b, int ldb) {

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
                    long idx_i = ((long)i) * ((long)ldb) + ((long)j);      /* b[i,j] */
                    long idx_p = ((long)pivot) * ((long)ldb) + ((long)j);  /* b[pivot,j] */
                    float _Complex tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }

        /* Forward substitution: Solve L*Y = B */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 1; i < n; i++) {
                float _Complex sum = b[((long)i) * ((long)ldb) + ((long)j)];  /* b[i,j] */
                for (int k = 0; k < i; k++) {
                    long idx_ik = ((long)i) * ((long)lda) + ((long)k);  /* a[i,k] = L[i,k] */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);  /* b[k,j] */
                    float aik_re = (__real__ a[idx_ik]);
                    float aik_im = (__imag__ a[idx_ik]);
                    float bkj_re = (__real__ b[idx_kj]);
                    float bkj_im = (__imag__ b[idx_kj]);
                    float prod_re = (aik_re * bkj_re) - (aik_im * bkj_im);
                    float prod_im = (aik_re * bkj_im) + (aik_im * bkj_re);
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                b[((long)i) * ((long)ldb) + ((long)j)] = sum;
            }
        }

        /* Back substitution: Solve U*X = Y */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                float _Complex sum = b[((long)i) * ((long)ldb) + ((long)j)];  /* b[i,j] */
                long idx_diag = ((long)i) * ((long)lda) + ((long)i);          /* a[i,i] */
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = ((long)i) * ((long)lda) + ((long)k);  /* a[i,k] = U[i,k] */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);  /* b[k,j] */
                    float aik_re = (__real__ a[idx_ik]);
                    float aik_im = (__imag__ a[idx_ik]);
                    float bkj_re = (__real__ b[idx_kj]);
                    float bkj_im = (__imag__ b[idx_kj]);
                    float prod_re = (aik_re * bkj_re) - (aik_im * bkj_im);
                    float prod_im = (aik_re * bkj_im) + (aik_im * bkj_re);
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                float diag_re = (__real__ a[idx_diag]);
                float diag_im = (__imag__ a[idx_diag]);
                float sum_re = (__real__ sum);
                float sum_im = (__imag__ sum);
                float inv_re, inv_im;
                if (fabsf(diag_re) >= fabsf(diag_im)) {
                    float t = diag_im / diag_re;
                    float s = 1.0F / (diag_re * (1.0F + t * t));
                    inv_re =  s;
                    inv_im = -t * s;
                } else {
                    float t = diag_re / diag_im;
                    float s = 1.0F / (diag_im * (1.0F + t * t));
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
                float _Complex sum = b[((long)i) * ((long)ldb) + ((long)j)];  /* b[i,j] */
                for (int k = 0; k < i; k++) {
                    /* U^H[i][k] = conj(U[k][i]) = conj(a[k*lda + i]) */
                    long idx_ki = ((long)k) * ((long)lda) + ((long)i);  /* a[k,i] */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);  /* b[k,j] */
                    float aki_re =  (__real__ a[idx_ki]);
                    float aki_im = -(__imag__ a[idx_ki]);  /* conjugate */
                    float bkj_re = (__real__ b[idx_kj]);
                    float bkj_im = (__imag__ b[idx_kj]);
                    float prod_re = (aki_re * bkj_re) - (aki_im * bkj_im);
                    float prod_im = (aki_re * bkj_im) + (aki_im * bkj_re);
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                /* U^H[i][i] = conj(U[i][i]) = conj(a[i*lda + i]) */
                long idx_diag = ((long)i) * ((long)lda) + ((long)i);
                float diag_re =  (__real__ a[idx_diag]);
                float diag_im = -(__imag__ a[idx_diag]);  /* conjugate */
                float sum_re = (__real__ sum);
                float sum_im = (__imag__ sum);
                float inv_re, inv_im;
                if (fabsf(diag_re) >= fabsf(diag_im)) {
                    float t = diag_im / diag_re;
                    float s = 1.0F / (diag_re * (1.0F + t * t));
                    inv_re =  s;
                    inv_im = -t * s;
                } else {
                    float t = diag_re / diag_im;
                    float s = 1.0F / (diag_im * (1.0F + t * t));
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
                float _Complex sum = b[((long)i) * ((long)ldb) + ((long)j)];  /* b[i,j] */
                for (int k = i + 1; k < n; k++) {
                    /* L^H[i][k] = conj(L[k][i]) = conj(a[k*lda + i]) */
                    long idx_ki = ((long)k) * ((long)lda) + ((long)i);  /* a[k,i] */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);  /* b[k,j] */
                    float aki_re =  (__real__ a[idx_ki]);
                    float aki_im = -(__imag__ a[idx_ki]);  /* conjugate */
                    float bkj_re = (__real__ b[idx_kj]);
                    float bkj_im = (__imag__ b[idx_kj]);
                    float prod_re = (aki_re * bkj_re) - (aki_im * bkj_im);
                    float prod_im = (aki_re * bkj_im) + (aki_im * bkj_re);
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                b[((long)i) * ((long)ldb) + ((long)j)] = sum;
            }
        }

        /* Apply inverse permutation P^T */
        for (int i = n - 1; i >= 0; i--) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i) * ((long)ldb) + ((long)j);      /* b[i,j] */
                    long idx_p = ((long)pivot) * ((long)ldb) + ((long)j);  /* b[pivot,j] */
                    float _Complex tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
    }

    return 0;
}

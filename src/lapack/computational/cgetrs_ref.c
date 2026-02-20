#include <stddef.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"
#include <math.h>

/**
 * CGETRS - Solve linear system using LU factorization (complex single precision)
 *
 * Solves a system of linear equations A*X = B using the LU factorization
 * computed by CGETRF. Given PA = LU, solves A*X = B or A^H*X = B.
 */
int cgetrs_ref(char trans, int n, int nrhs, const float _Complex *a, int lda,
               const int *ipiv, float _Complex *b, int ldb) {
    
    if (n < 0 || nrhs < 0 || lda < (n > 1 ? n : 1) || ldb < (n > 1 ? n : 1)) {
        return 1;
    }
    
    if (n == 0 || nrhs == 0) { return 0; }
    
    if (trans == 'N') {
        /* Solve A*X = B */
        
        for (int i = 0; i < n; i++) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i) + (((long)j) * ((long)ldb));
                    long idx_p = ((long)pivot) + (((long)j) * ((long)ldb));
                    float _Complex tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
        
        /* Solve L*Y = B */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 1; i < n; i++) {
                float _Complex sum = b[((long)i) + (((long)j) * ((long)ldb))];
                for (int k = 0; k < i; k++) {
                    long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                    long idx_kj = ((long)k) + (((long)j) * ((long)ldb));
                    float aik_re = (__real__ a[idx_ik]);
                    float aik_im = (__imag__ a[idx_ik]);
                    float bkj_re = (__real__ b[idx_kj]);
                    float bkj_im = (__imag__ b[idx_kj]);
                    float prod_re = (aik_re * bkj_re) - (aik_im * bkj_im);
                    float prod_im = (aik_re * bkj_im) + (aik_im * bkj_re);
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                b[((long)i) + (((long)j) * ((long)ldb))] = sum;
            }
        }
        
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                float _Complex sum = b[((long)i) + (((long)j) * ((long)ldb))];
                long idx_diag = ((long)i) + (((long)i) * ((long)lda));
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                    long idx_kj = ((long)k) + (((long)j) * ((long)ldb));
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
                float diag_mag_sq = (diag_re * diag_re) + (diag_im * diag_im);
                float sum_re = (__real__ sum);
                float sum_im = (__imag__ sum);
                (__real__ b[((long)i) + (((long)j) * ((long)ldb))]) = ((sum_re * diag_re) + (sum_im * diag_im)) / diag_mag_sq;
                (__imag__ b[((long)i) + (((long)j) * ((long)ldb))]) = ((sum_im * diag_re) - (sum_re * diag_im)) / diag_mag_sq;
            }
        }
        
    } else if (trans == 'C') {
        /* Solve A^H*X = B */
        
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                float _Complex sum = b[((long)i) + (((long)j) * ((long)ldb))];
                for (int k = 0; k < i; k++) {
                    long idx_ki = ((long)k) + (((long)i) * ((long)lda));
                    long idx_kj = ((long)k) + (((long)j) * ((long)ldb));
                    float aki_re = (__real__ a[idx_ki]);
                    float aki_im = (__imag__ a[idx_ki]);
                    float bkj_re = (__real__ b[idx_kj]);
                    float bkj_im = (__imag__ b[idx_kj]);
                    float prod_re = (aki_re * bkj_re) + (aki_im * bkj_im);
                    float prod_im = (aki_re * bkj_im) - (aki_im * bkj_re);
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                long idx_diag = ((long)i) + (((long)i) * ((long)lda));
                float diag_re = (__real__ a[idx_diag]);
                float diag_im = (__imag__ a[idx_diag]);
                float diag_mag_sq = (diag_re * diag_re) + (diag_im * diag_im);
                float sum_re = (__real__ sum);
                float sum_im = (__imag__ sum);
                (__real__ b[((long)i) + (((long)j) * ((long)ldb))]) = ((sum_re * diag_re) + (sum_im * diag_im)) / diag_mag_sq;
                (__imag__ b[((long)i) + (((long)j) * ((long)ldb))]) = ((sum_im * diag_re) - (sum_re * diag_im)) / diag_mag_sq;
            }
        }
        
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 1; i--) {
                float _Complex sum = b[((long)i) + (((long)j) * ((long)ldb))];
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                    long idx_kj = ((long)k) + (((long)j) * ((long)ldb));
                    float aik_re = (__real__ a[idx_ik]);
                    float aik_im = (__imag__ a[idx_ik]);
                    float bkj_re = (__real__ b[idx_kj]);
                    float bkj_im = (__imag__ b[idx_kj]);
                    float prod_re = (aik_re * bkj_re) + (aik_im * bkj_im);
                    float prod_im = (aik_re * bkj_im) - (aik_im * bkj_re);
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                b[((long)i) + (((long)j) * ((long)ldb))] = sum;
            }
        }
        
        for (int i = n - 1; i >= 0; i--) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i) + (((long)j) * ((long)ldb));
                    long idx_p = ((long)pivot) + (((long)j) * ((long)ldb));
                    float _Complex tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
    }
    
    return 0;
}

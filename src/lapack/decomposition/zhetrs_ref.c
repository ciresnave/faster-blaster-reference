#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/**
 * ZHETRS - Solve Hermitian matrix system A*X=B (complex double precision)
 * Assumes A is Hermitian and has been factorized via ZGETRF or ZHETRF
 */
int zhetrs_ref(const char *uplo, int n, int nrhs, const double _Complex *a, int lda, const int *ipiv, double _Complex *b, int ldb, int *info) {
    if (n < 0) {
        *info = -2;
        return -2;
    }
    if (nrhs < 0) {
        *info = -3;
        return -3;
    }
    if (lda < ((n > 1) ? n : 1)) {
        *info = -5;
        return -5;
    }
    if (ldb < ((n > 1) ? n : 1)) {
        *info = -8;
        return -8;
    }
    
    *info = 0;
    
    // For upper triangular factorization
    if (*uplo == 'U') {
        // Forward elimination: solve D*L^H*X = B using L^H from ZHETRF
        for (int col = 0; col < nrhs; col++) {
            // Solve L^H*Y = B(col) using unit lower triangular (conjugate transpose) from stored factorization
            for (int i = 1; i < n; i++) {
                double _Complex sum = b[i + (((long)col) * ((long)ldb))];
                for (int k = 0; k < i; k++) {
                    double _Complex aik = a[k + (((long)i) * ((long)lda))];
                    double _Complex conj_aik_re = (__real__ aik);
                    double _Complex conj_aik_im = -((__imag__ aik));
                    
                    double prod_re = (conj_aik_re * (__real__ b[k + (((long)col) * ((long)ldb))])) - 
                                    (conj_aik_im * (__imag__ b[k + (((long)col) * ((long)ldb))]));
                    double prod_im = (conj_aik_re * (__imag__ b[k + (((long)col) * ((long)ldb))])) + 
                                    (conj_aik_im * (__real__ b[k + (((long)col) * ((long)ldb))]));
                    
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                b[i + (((long)col) * ((long)ldb))] = sum;
            }
            
            // Solve D*Z = Y where D is from diagonal pivots (real diagonal)
            for (int i = 0; i < n; i++) {
                double diag_re = __real__ a[i + (((long)i) * ((long)lda))];
                double diag_im = __imag__ a[i + (((long)i) * ((long)lda))];
                
                double mag_sq = (diag_re * diag_re) + (diag_im * diag_im);
                if (mag_sq == 0.0) {
                    *info = i + 1;
                    return i + 1;
                }
                double div_re = (__real__ b[i + (((long)col) * ((long)ldb))]) * diag_re / mag_sq;
                double div_im = (__imag__ b[i + (((long)col) * ((long)ldb))]) * diag_re / mag_sq;
                
                (__real__ b[i + (((long)col) * ((long)ldb))]) = div_re;
                (__imag__ b[i + (((long)col) * ((long)ldb))]) = div_im;
            }
            
            // Solve L*X = Z backward substitution
            for (int i = n - 2; i >= 0; i--) {
                double _Complex sum = b[i + (((long)col) * ((long)ldb))];
                for (int k = i + 1; k < n; k++) {
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    double prod_re = ((__real__ aik) * (__real__ b[k + (((long)col) * ((long)ldb))])) - 
                                    ((__imag__ aik) * (__imag__ b[k + (((long)col) * ((long)ldb))]));
                    double prod_im = ((__real__ aik) * (__imag__ b[k + (((long)col) * ((long)ldb))])) + 
                                    ((__imag__ aik) * (__real__ b[k + (((long)col) * ((long)ldb))]));
                    
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                b[i + (((long)col) * ((long)ldb))] = sum;
            }
        }
    } else {
        // For lower triangular storage
        for (int col = 0; col < nrhs; col++) {
            // Solve L*Y = B using unit lower triangular from stored factorization
            for (int i = 1; i < n; i++) {
                double _Complex sum = b[i + (((long)col) * ((long)ldb))];
                for (int k = 0; k < i; k++) {
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    double prod_re = ((__real__ aik) * (__real__ b[k + (((long)col) * ((long)ldb))])) - 
                                    ((__imag__ aik) * (__imag__ b[k + (((long)col) * ((long)ldb))]));
                    double prod_im = ((__real__ aik) * (__imag__ b[k + (((long)col) * ((long)ldb))])) + 
                                    ((__imag__ aik) * (__real__ b[k + (((long)col) * ((long)ldb))]));
                    
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                b[i + (((long)col) * ((long)ldb))] = sum;
            }
            
            // Solve D*Z = Y where D is from diagonal pivots (real diagonal)
            for (int i = 0; i < n; i++) {
                double diag_re = __real__ a[i + (((long)i) * ((long)lda))];
                double diag_im = __imag__ a[i + (((long)i) * ((long)lda))];
                
                double mag_sq = (diag_re * diag_re) + (diag_im * diag_im);
                if (mag_sq == 0.0) {
                    *info = i + 1;
                    return i + 1;
                }
                double div_re = (__real__ b[i + (((long)col) * ((long)ldb))]) * diag_re / mag_sq;
                double div_im = (__imag__ b[i + (((long)col) * ((long)ldb))]) * diag_re / mag_sq;
                
                (__real__ b[i + (((long)col) * ((long)ldb))]) = div_re;
                (__imag__ b[i + (((long)col) * ((long)ldb))]) = div_im;
            }
            
            // Solve L^H*X = Z backward substitution
            for (int i = n - 2; i >= 0; i--) {
                double _Complex sum = b[i + (((long)col) * ((long)ldb))];
                for (int k = i + 1; k < n; k++) {
                    double _Complex akl = a[k + (((long)i) * ((long)lda))];
                    double _Complex conj_akl_re = (__real__ akl);
                    double _Complex conj_akl_im = -((__imag__ akl));
                    
                    double prod_re = (conj_akl_re * (__real__ b[k + (((long)col) * ((long)ldb))])) - 
                                    (conj_akl_im * (__imag__ b[k + (((long)col) * ((long)ldb))]));
                    double prod_im = (conj_akl_re * (__imag__ b[k + (((long)col) * ((long)ldb))])) + 
                                    (conj_akl_im * (__real__ b[k + (((long)col) * ((long)ldb))]));
                    
                    (__real__ sum) = (__real__ sum) - prod_re;
                    (__imag__ sum) = (__imag__ sum) - prod_im;
                }
                b[i + (((long)col) * ((long)ldb))] = sum;
            }
        }
    }
    
    return 0;
}



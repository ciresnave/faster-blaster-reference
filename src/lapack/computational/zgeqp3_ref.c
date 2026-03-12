#include <stdlib.h>
#include <fbr_export.h>
#include <stddef.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"

/**
 * Forward declarations
 */
FBR_EXPORT void zlarf_ref(char side, char trans, int m, int n,
               const double _Complex *v, int incv, double _Complex tau,
               double _Complex *c, int ldc);

/**
 * ZGEQP3 - Compute QR factorization with column pivoting (complex double precision)
 *
 * Same algorithm as SGEQP3 but for complex double precision matrices.
 */
FBR_EXPORT int zgeqp3_ref(int m, int n, double _Complex *a, int lda,
                int *jpvt, double _Complex *tau) {
    
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) { return 1; }
    if (m == 0 || n == 0) { return 0; }
    
    int k = (m < n) ? m : n;
    
    for (int j = 0; j < n; j++) {
        jpvt[j] = j + 1;
    }
    
    double norms_buf[1024];
    double *norms = (n <= 1024) ? norms_buf : (double *)malloc(n * sizeof(double));
    if (norms == NULL) { return -1; }
    
    for (int j = 0; j < n; j++) {
        double norm_sq = 0.0;
        for (int i = 0; i < m; i++) {
            long idx = i + ((((long)j) * ((long)lda)));
            double aij_re = (__real__ a[idx]);
            double aij_im = (__imag__ a[idx]);
            norm_sq += (aij_re * aij_re) + (aij_im * aij_im);
        }
        norms[j] = sqrt(norm_sq);
    }
    
    for (int i = 0; i < k; i++) {
        int pivot_col = i;
        double max_norm = norms[i];
        for (int j = i + 1; j < n; j++) {
            if (norms[j] > max_norm) {
                max_norm = norms[j];
                pivot_col = j;
            }
        }
        
        if (pivot_col != i) {
            for (int row = 0; row < m; row++) {
                long idx_i = row + ((((long)i) * ((long)lda)));
                long idx_p = row + ((((long)pivot_col) * ((long)lda)));
                double _Complex tmp = a[idx_i];
                a[idx_i] = a[idx_p];
                a[idx_p] = tmp;
            }
            int tmp_jpvt = jpvt[i];
            jpvt[i] = jpvt[pivot_col];
            jpvt[pivot_col] = tmp_jpvt;
            double tmp_norm = norms[i];
            norms[i] = norms[pivot_col];
            norms[pivot_col] = tmp_norm;
        }
        
        if (i < m) {
            long idx_diag = i + ((((long)i) * ((long)lda)));
            double _Complex alpha = a[idx_diag];
            double sigma = 0.0;
            for (int j = i + 1; j < m; j++) {
                long idx = j + ((((long)i) * ((long)lda)));
                double aji_re = (__real__ a[idx]);
                double aji_im = (__imag__ a[idx]);
                sigma += (aji_re * aji_re) + (aji_im * aji_im);
            }
            sigma = sqrt(sigma);
            
            double alpha_re = (__real__ alpha);
            double alpha_im = (__imag__ alpha);
            double alpha_mag_sq = (alpha_re * alpha_re) + (alpha_im * alpha_im);
            
            if (sigma == 0.0 && alpha_mag_sq == 0.0) {
                tau[i] = 0.0;
            } else {
                double mag_sum = sqrt(alpha_mag_sq + (sigma * sigma));
                double _Complex new_alpha;
                
                if (alpha_re <= 0.0 && alpha_im == 0.0) {
                    (__real__ new_alpha) = -mag_sum;
                    (__imag__ new_alpha) = 0.0;
                } else {
                    (__real__ new_alpha) = alpha_re;
                    (__imag__ new_alpha) = alpha_im;
                    double scale = mag_sum / sqrt(mag_sum + fabs(alpha_re));
                    (__real__ new_alpha) = alpha_re + scale;
                    (__imag__ new_alpha) = alpha_im;
                }
                
                double denom_re = (__real__ new_alpha);
                double denom_im = (__imag__ new_alpha);
                double denom_mag_sq = (denom_re * denom_re) + (denom_im * denom_im);
                
                (__real__ tau[i]) = (alpha_re - denom_re) / denom_mag_sq;
                (__imag__ tau[i]) = (alpha_im - denom_im) / denom_mag_sq;
                
                for (int j = i + 1; j < m; j++) {
                    long idx = j + ((((long)i) * ((long)lda)));
                    double aij_re = (__real__ a[idx]);
                    double aij_im = (__imag__ a[idx]);
                    (__real__ a[idx]) = aij_re / denom_re;
                    (__imag__ a[idx]) = aij_im / denom_im;
                }
                a[idx_diag] = new_alpha;
            }
        } else {
            tau[i] = 0.0;
        }
        
        if ((i < n - 1) && (((__real__ tau[i]) != 0.0) || ((__imag__ tau[i]) != 0.0))) {
            long idx_diag = i + ((((long)i) * ((long)lda)));
            zlarf_ref('L', 'N', (m - i), (n - i - 1),
                     &a[idx_diag], 1, tau[i],
                     &a[idx_diag + ((long)lda)], lda);
        }
        
        if (i < n - 1) {
            for (int j = i + 1; j < n; j++) {
                double norm_sq = 0.0;
                for (int l = i + 1; l < m; l++) {
                    long idx = l + ((((long)j) * ((long)lda)));
                    double alj_re = (__real__ a[idx]);
                    double alj_im = (__imag__ a[idx]);
                    norm_sq += (alj_re * alj_re) + (alj_im * alj_im);
                }
                norms[j] = sqrt(norm_sq);
            }
        }
    }
    
    if (norms != norms_buf) { free(norms); }
    return 0;
}


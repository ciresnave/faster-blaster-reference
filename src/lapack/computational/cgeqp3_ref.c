#include <stdlib.h>
#include <fbr_export.h>
#include <stddef.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"

/* clarf_ref is implemented in src/lapack/auxiliary/clarf.c */
extern void clarf_ref(char side, char trans, int m, int n,
                      const float _Complex *v, int incv,
                      float _Complex tau, float _Complex *c, int ldc);

/**
 * CGEQP3 - Compute QR factorization with column pivoting (complex single precision)
 *
 * Same algorithm as SGEQP3 but for complex single precision matrices.
 */
FBR_EXPORT int cgeqp3_ref(int m, int n, float _Complex *a, int lda,
                int *jpvt, float _Complex *tau) {
    
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) { return 1; }
    if (m == 0 || n == 0) { return 0; }
    
    int k = (m < n) ? m : n;
    
    for (int j = 0; j < n; j++) {
        jpvt[j] = j + 1;
    }
    
    float norms_buf[1024];
    float *norms = (n <= 1024) ? norms_buf : (float *)malloc(n * sizeof(float));
    if (norms == NULL) { return -1; }
    
    for (int j = 0; j < n; j++) {
        float norm_sq = 0.0F;
        for (int i = 0; i < m; i++) {
            long idx = i + ((((long)j) * ((long)lda)));
            float aij_re = (__real__ a[idx]);
            float aij_im = (__imag__ a[idx]);
            norm_sq += (aij_re * aij_re) + (aij_im * aij_im);
        }
        norms[j] = sqrtf(norm_sq);
    }
    
    for (int i = 0; i < k; i++) {
        int pivot_col = i;
        float max_norm = norms[i];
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
                float _Complex tmp = a[idx_i];
                a[idx_i] = a[idx_p];
                a[idx_p] = tmp;
            }
            int tmp_jpvt = jpvt[i];
            jpvt[i] = jpvt[pivot_col];
            jpvt[pivot_col] = tmp_jpvt;
            float tmp_norm = norms[i];
            norms[i] = norms[pivot_col];
            norms[pivot_col] = tmp_norm;
        }
        
        if (i < m) {
            long idx_diag = i + ((((long)i) * ((long)lda)));
            float _Complex alpha = a[idx_diag];
            float sigma = 0.0F;
            for (int j = i + 1; j < m; j++) {
                long idx = j + ((((long)i) * ((long)lda)));
                float aji_re = (__real__ a[idx]);
                float aji_im = (__imag__ a[idx]);
                sigma += (aji_re * aji_re) + (aji_im * aji_im);
            }
            sigma = sqrtf(sigma);
            
            float alpha_re = (__real__ alpha);
            float alpha_im = (__imag__ alpha);
            float alpha_mag_sq = (alpha_re * alpha_re) + (alpha_im * alpha_im);
            
            if (sigma == 0.0F && alpha_mag_sq == 0.0F) {
                tau[i] = 0.0F;
            } else {
                float mag_sum = sqrtf(alpha_mag_sq + (sigma * sigma));
                float _Complex new_alpha;
                
                if (alpha_re <= 0.0F && alpha_im == 0.0F) {
                    (__real__ new_alpha) = -mag_sum;
                    (__imag__ new_alpha) = 0.0F;
                } else {
                    (__real__ new_alpha) = alpha_re;
                    (__imag__ new_alpha) = alpha_im;
                    float scale = mag_sum / sqrtf(mag_sum + fabsf(alpha_re));
                    (__real__ new_alpha) = alpha_re + scale;
                    (__imag__ new_alpha) = alpha_im;
                }
                
                float denom_re = (__real__ new_alpha);
                float denom_im = (__imag__ new_alpha);
                float denom_mag_sq = (denom_re * denom_re) + (denom_im * denom_im);
                
                (__real__ tau[i]) = (alpha_re - denom_re) / denom_mag_sq;
                (__imag__ tau[i]) = (alpha_im - denom_im) / denom_mag_sq;
                
                for (int j = i + 1; j < m; j++) {
                    long idx = j + ((((long)i) * ((long)lda)));
                    float aij_re = (__real__ a[idx]);
                    float aij_im = (__imag__ a[idx]);
                    (__real__ a[idx]) = aij_re / denom_re;
                    (__imag__ a[idx]) = aij_im / denom_im;
                }
                a[idx_diag] = new_alpha;
            }
        } else {
            tau[i] = 0.0F;
        }
        
        if ((i < n - 1) && (((__real__ tau[i]) != 0.0F) || ((__imag__ tau[i]) != 0.0F))) {
            long idx_diag = i + ((((long)i) * ((long)lda)));
            clarf_ref('L', 'N', (m - i), (n - i - 1),
                     &a[idx_diag], 1, tau[i],
                     &a[idx_diag + ((long)lda)], lda);
        }
        
        if (i < n - 1) {
            for (int j = i + 1; j < n; j++) {
                float norm_sq = 0.0F;
                for (int l = i + 1; l < m; l++) {
                    long idx = l + ((((long)j) * ((long)lda)));
                    float alj_re = (__real__ a[idx]);
                    float alj_im = (__imag__ a[idx]);
                    norm_sq += (alj_re * alj_re) + (alj_im * alj_im);
                }
                norms[j] = sqrtf(norm_sq);
            }
        }
    }
    
    if (norms != norms_buf) { free(norms); }
    return 0;
}


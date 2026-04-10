#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

/**
 * CLARFT - Form triangular factor T of a block reflector (complex single precision)
 *
 * Computes a triangular matrix T such that H = I - V*T*V^H applies
 * the block Householder transformation represented by the vectors in V
 * and the scalar factors in tau (where H is Hermitian, using conjugate transpose).
 *
 * This is used in QR factorization to apply multiple Householder reflections
 * efficiently via the block operation: C := H*C = (I - V*T*V^H)*C
 */
void clarft_ref(char direct, char storev, int n, int k, const float _Complex *v, int ldv,
                const float _Complex *tau, float _Complex *t, int ldt) {
    
    if (n <= 0 || k <= 0) {
        return;
    }
    
    int forward = (direct == 'F' || direct == 'f');
    int columnwise = (storev == 'C' || storev == 'c');
    
    /* Initialize T to zero */
    for (int j = 0; j < k; j++) {
        for (int i = 0; i < k; i++) {
            long idx = ((long)i) + (((long)j) * ((long)ldt));
            (__real__ t[idx]) = 0.0F;
            (__imag__ t[idx]) = 0.0F;
        }
    }
    
    if (forward) {
        /* Forward direction: build T column by column */
        for (int i = 0; i < k; i++) {
            if (((__real__ tau[i]) == 0.0F) && ((__imag__ tau[i]) == 0.0F)) {
                continue;
            }
            
            /* T(i,i) = tau(i) */
            long diag_idx = ((long)i) + (((long)i) * ((long)ldt));
            t[diag_idx] = tau[i];
            
            if (i > 0) {
                /* Compute T(0:i-1, i) = -tau(i) * V^H * V(:,i) * T(0:i-1, 0:i-1) */
                /* First compute w = V^H(0:i-1, i+1:n) * V(i+1:n, i) */
                for (int j = 0; j < i; j++) {
                    float _Complex sum = 0.0F;
                    
                    if (columnwise) {
                        /* V is stored in columns */
                        for (int l = i; l < n; l++) {
                            long idx1 = ((long)l) + (((long)j) * ((long)ldv));
                            long idx2 = ((long)l) + (((long)i) * ((long)ldv));
                            
                            float vj_re = (__real__ v[idx1]);
                            float vj_im = -(__imag__ v[idx1]);
                            float vi_re = (__real__ v[idx2]);
                            float vi_im = (__imag__ v[idx2]);
                            
                            float prod_re = (vj_re * vi_re) - (vj_im * vi_im);
                            float prod_im = (vj_re * vi_im) + (vj_im * vi_re);
                            
                            (__real__ sum) += prod_re;
                            (__imag__ sum) += prod_im;
                        }
                    } else {
                        /* V is stored in rows */
                        for (int l = i; l < n; l++) {
                            long idx1 = ((long)j) + (((long)l) * ((long)ldv));
                            long idx2 = ((long)i) + (((long)l) * ((long)ldv));
                            
                            float vj_re = (__real__ v[idx1]);
                            float vj_im = -(__imag__ v[idx1]);
                            float vi_re = (__real__ v[idx2]);
                            float vi_im = (__imag__ v[idx2]);
                            
                            float prod_re = (vj_re * vi_re) - (vj_im * vi_im);
                            float prod_im = (vj_re * vi_im) + (vj_im * vi_re);
                            
                            (__real__ sum) += prod_re;
                            (__imag__ sum) += prod_im;
                        }
                    }
                    
                    /* Compute contribution: -tau(i) * sum * T(j, 0:j) */
                    float _Complex tmp_neg_sum;
                    (__real__ tmp_neg_sum) = -((__real__ sum));
                    (__imag__ tmp_neg_sum) = -((__imag__ sum));
                    
                    float _Complex tmp;
                    (__real__ tmp) = ((__real__ tau[i]) * (__real__ tmp_neg_sum)) - ((__imag__ tau[i]) * (__imag__ tmp_neg_sum));
                    (__imag__ tmp) = ((__real__ tau[i]) * (__imag__ tmp_neg_sum)) + ((__imag__ tau[i]) * (__real__ tmp_neg_sum));
                    
                    /* T(j,i) += tmp * T(j,j) + ... */
                    for (int l = 0; l <= j; l++) {
                        long idx_ji = ((long)j) + (((long)i) * ((long)ldt));
                        long idx_lj = ((long)l) + (((long)j) * ((long)ldt));
                        
                        float tlj_re = (__real__ t[idx_lj]);
                        float tlj_im = (__imag__ t[idx_lj]);
                        float tmp_re = (__real__ tmp);
                        float tmp_im = (__imag__ tmp);
                        
                        float prod_re = (tlj_re * tmp_re) - (tlj_im * tmp_im);
                        float prod_im = (tlj_re * tmp_im) + (tlj_im * tmp_re);
                        
                        (__real__ t[idx_ji]) += prod_re;
                        (__imag__ t[idx_ji]) += prod_im;
                    }
                }
            }
        }
    } else {
        /* Backward direction: build T from bottom to top */
        for (int i = k - 1; i >= 0; i--) {
            if (((__real__ tau[i]) == 0.0F) && ((__imag__ tau[i]) == 0.0F)) {
                continue;
            }
            
            /* T(i,i) = tau(i) */
            long diag_idx = ((long)i) + (((long)i) * ((long)ldt));
            t[diag_idx] = tau[i];
            
            if (i < k - 1) {
                /* Compute T(i+1:k-1, i) similarly */
                for (int j = i + 1; j < k; j++) {
                    float _Complex sum = 0.0F;
                    
                    if (columnwise) {
                        /* V is stored in columns */
                        for (int l = 0; l <= i; l++) {
                            long idx1 = ((long)l) + (((long)j) * ((long)ldv));
                            long idx2 = ((long)l) + (((long)i) * ((long)ldv));
                            
                            float vj_re = (__real__ v[idx1]);
                            float vj_im = -(__imag__ v[idx1]);
                            float vi_re = (__real__ v[idx2]);
                            float vi_im = (__imag__ v[idx2]);
                            
                            float prod_re = (vj_re * vi_re) - (vj_im * vi_im);
                            float prod_im = (vj_re * vi_im) + (vj_im * vi_re);
                            
                            (__real__ sum) += prod_re;
                            (__imag__ sum) += prod_im;
                        }
                    } else {
                        /* V is stored in rows */
                        for (int l = 0; l <= i; l++) {
                            long idx1 = ((long)j) + (((long)l) * ((long)ldv));
                            long idx2 = ((long)i) + (((long)l) * ((long)ldv));
                            
                            float vj_re = (__real__ v[idx1]);
                            float vj_im = -(__imag__ v[idx1]);
                            float vi_re = (__real__ v[idx2]);
                            float vi_im = (__imag__ v[idx2]);
                            
                            float prod_re = (vj_re * vi_re) - (vj_im * vi_im);
                            float prod_im = (vj_re * vi_im) + (vj_im * vi_re);
                            
                            (__real__ sum) += prod_re;
                            (__imag__ sum) += prod_im;
                        }
                    }
                    
                    float _Complex tmp_neg_sum;
                    (__real__ tmp_neg_sum) = -((__real__ sum));
                    (__imag__ tmp_neg_sum) = -((__imag__ sum));
                    
                    float _Complex tmp;
                    (__real__ tmp) = ((__real__ tau[i]) * (__real__ tmp_neg_sum)) - ((__imag__ tau[i]) * (__imag__ tmp_neg_sum));
                    (__imag__ tmp) = ((__real__ tau[i]) * (__imag__ tmp_neg_sum)) + ((__imag__ tau[i]) * (__real__ tmp_neg_sum));
                    
                    for (int l = j; l < k; l++) {
                        long idx_ji = ((long)j) + (((long)i) * ((long)ldt));
                        long idx_lj = ((long)l) + (((long)j) * ((long)ldt));
                        
                        float tlj_re = (__real__ t[idx_lj]);
                        float tlj_im = (__imag__ t[idx_lj]);
                        float tmp_re = (__real__ tmp);
                        float tmp_im = (__imag__ tmp);
                        
                        float prod_re = (tlj_re * tmp_re) - (tlj_im * tmp_im);
                        float prod_im = (tlj_re * tmp_im) + (tlj_im * tmp_re);
                        
                        (__real__ t[idx_ji]) += prod_re;
                        (__imag__ t[idx_ji]) += prod_im;
                    }
                }
            }
        }
    }
}


/* Fortran-compatible wrapper for CLARFT */
FBR_EXPORT void clarft_(const char *direct, const char *storev, const int *n, const int *k, const float _Complex *v,
                        const int *ldv, const float _Complex *tau, float _Complex *t, const int *ldt) {
    clarft_ref(*direct, *storev, *n, *k, v, *ldv, tau, t, *ldt);
}

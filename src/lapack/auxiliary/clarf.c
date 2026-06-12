#include <stdlib.h>
#include <fbr_export.h>
#include "../../../include/complex_math_builtins.h"

/**
 * CLARF - Apply an elementary reflector H to a general matrix C (complex single precision)
 *
 * Applies an elementary reflector H to a general m-by-n matrix C,
 * from either the left or the right. H is represented in the form:
 *   H = I - tau * v * v^H (for Hermitian reflector)
 */
void clarf_ref(char side, char trans, int m, int n, const float _Complex *v, int incv,
               float _Complex tau, float _Complex *c, int ldc) {
    float _Complex tau_effective =
        (trans == 'C' || trans == 'c' || trans == 'T' || trans == 't') ? conjf(tau) : tau;

    if (m <= 0 || n <= 0 || v == NULL || c == NULL) {
        return;
    }

    float tau_abs = sqrtf(((__real__ tau_effective) * (__real__ tau_effective)) +
                          ((__imag__ tau_effective) * (__imag__ tau_effective)));
    if (tau_abs < 1e-6F) {
        return;  /* H = I, nothing to do */
    }

    if (side == 'L' || side == 'l') {
        /* Apply H = I - tau*v*v^H on the left: C := H*C
         * For complex: H = I - tau*v*conj(v)^T
         */
        float _Complex *w = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
        if (w == NULL) {
            return;
        }
        
        /* Compute w = conj(v)^T * C (conjugate of v^T times C) */
        for (int j = 0; j < n; j++) {
            (__real__ w[j]) = 0.0F;
            (__imag__ w[j]) = 0.0F;
            for (int i = 0; i < m; i++) {
                long idx_v = (long)i * (long)incv;
                long idx_c = ((long)j * (long)ldc) + (long)i;
                
                /* Conjugate of v[i] */
                float v_re = (__real__ v[idx_v]);
                float v_im = -(__imag__ v[idx_v]);
                float c_re = (__real__ c[idx_c]);
                float c_im = (__imag__ c[idx_c]);
                
                /* Complex multiplication: conj(v[i]) * c[i,j] */
                float prod_re = (v_re * c_re) - (v_im * c_im);
                float prod_im = (v_re * c_im) + (v_im * c_re);
                
                (__real__ w[j]) += prod_re;
                (__imag__ w[j]) += prod_im;
            }
        }

        /* Compute C := C - tau * v * w  (no conjugation of w) */
        for (int i = 0; i < m; i++) {
            long idx_v = (long)i * (long)incv;
            float _Complex vi = v[idx_v];

            for (int j = 0; j < n; j++) {
                long idx_c = ((long)j * (long)ldc) + (long)i;

                float w_re = (__real__ w[j]);
                float w_im = (__imag__ w[j]); /* NO conjugation */

                float _Complex product;
                (__real__ product) = ((__real__ tau_effective) * (__real__ vi)) -
                                     ((__imag__ tau_effective) * (__imag__ vi));
                (__imag__ product) = ((__real__ tau_effective) * (__imag__ vi)) +
                                     ((__imag__ tau_effective) * (__real__ vi));

                float _Complex update;
                (__real__ update) = ((__real__ product) * w_re) - ((__imag__ product) * w_im);
                (__imag__ update) = ((__real__ product) * w_im) + ((__imag__ product) * w_re);

                (__real__ c[idx_c]) -= (__real__ update);
                (__imag__ c[idx_c]) -= (__imag__ update);
            }
        }
        
        free(w);
        
    } else if (side == 'R' || side == 'r') {
        /* Apply H = I - tau*v*v^H on the right: C := C*H */
        float _Complex *w = (float _Complex *)malloc((size_t)m * sizeof(float _Complex));
        if (w == NULL) {
            return;
        }
        
        /* Compute w = C * v */
        for (int i = 0; i < m; i++) {
            (__real__ w[i]) = 0.0F;
            (__imag__ w[i]) = 0.0F;
            for (int j = 0; j < n; j++) {
                long idx_v = (long)j * (long)incv;
                long idx_c = ((long)j * (long)ldc) + (long)i;
                
                float c_re = (__real__ c[idx_c]);
                float c_im = (__imag__ c[idx_c]);
                float v_re = (__real__ v[idx_v]);
                float v_im = (__imag__ v[idx_v]);
                
                float prod_re = (c_re * v_re) - (c_im * v_im);
                float prod_im = (c_re * v_im) + (c_im * v_re);
                
                (__real__ w[i]) += prod_re;
                (__imag__ w[i]) += prod_im;
            }
        }
        
        /* Compute C := C - tau * w * conj(v)^T */
        for (int i = 0; i < m; i++) {
            float _Complex wi = tau_effective * w[i];
            
            for (int j = 0; j < n; j++) {
                long idx_v = (long)j * (long)incv;
                long idx_c = ((long)j * (long)ldc) + (long)i;
                
                float v_re = (__real__ v[idx_v]);
                float v_im = -(__imag__ v[idx_v]);  /* conjugate */
                
                float _Complex update;
                (__real__ update) = ((__real__ wi) * v_re) - ((__imag__ wi) * v_im);
                (__imag__ update) = ((__real__ wi) * v_im) + ((__imag__ wi) * v_re);
                
                (__real__ c[idx_c]) -= (__real__ update);
                (__imag__ c[idx_c]) -= (__imag__ update);
            }
        }
        
        free(w);
    }
}


/* Fortran-compatible wrapper for CLARF */
FBR_EXPORT void clarf_(char *side, char *trans, int *m, int *n,
            float _Complex *v, int *incv,
            float _Complex *tau, float _Complex *c, int *ldc) {
    if (!side || !trans || !m || !n || !incv || !tau || !ldc) {
        return;
    }

    if (*m <= 0 || *n <= 0) {
        return;
    }

    if (!v || !c) {
        return;
    }

    clarf_ref(*side, *trans, *m, *n, v, *incv, *tau, c, *ldc);
}


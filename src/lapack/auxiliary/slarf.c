#include <stdlib.h>
#include <fbr_export.h>

/**
 * SLARF - Apply an elementary reflector H to a general matrix C
 *
 * Applies an elementary reflector H to a general m-by-n matrix C,
 * from either the left or the right. H is represented in the form:
 *   H = I - tau * v * v^T
 *
 * Parameters:
 *   side:   'L' to apply H on the left (C := H*C)
 *           'R' to apply H on the right (C := C*H)
 *   trans:  'N' to apply H (not used in basic version)
 *           'T' to apply H^T (not used in basic version)
 *   m:      The number of rows of C
 *   n:      The number of columns of C
 *   v:      The vector defining the reflector (length n if side='R', length m if side='L')
 *   incv:   The increment between elements of v
 *   tau:    The scalar tau in H = I - tau*v*v^T
 *   c:      The m-by-n matrix C to which H is applied
 *   ldc:    The leading dimension of C
 */
FBR_EXPORT void slarf_ref(char side, char trans, int m, int n, const float *v, int incv,
               float tau, float *c, int ldc) {
    (void)trans;  /* Not used in this implementation */
    
    if (tau == 0.0F) {
        return;  /* H = I, nothing to do */
    }

    if (side == 'L' || side == 'l') {
        /* Apply H = I - tau*v*v^T on the left: C := H*C
         * Compute w = v^T * C (row vector of length n)
         * Then C := C - tau * v * w^T
         */
        
        /* Allocate workspace for w */
        float *w = (float *)malloc((size_t)n * sizeof(float));
        if (w == NULL) {
            return;
        }
        
        /* Compute w = v^T * C
         * This is equivalent to: w[j] = sum_i v[i] * C[i][j]
         */
        for (int j = 0; j < n; j++) {
            w[j] = 0.0F;
            for (int i = 0; i < m; i++) {
                long idx_v = (long)i * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                w[j] += v[idx_v] * c[idx_c];
            }
        }
        
        /* Compute C := C - tau * v * w^T
         * C[i,j] := C[i,j] - tau * v[i] * w[j]
         */
        for (int i = 0; i < m; i++) {
            long idx_v = (long)i * (long)incv;
            float vi = tau * v[idx_v];
            for (int j = 0; j < n; j++) {
                long idx_c = ((long)i * (long)ldc) + (long)j;
                c[idx_c] -= vi * w[j];
            }
        }
        
        free(w);
        
    } else if (side == 'R' || side == 'r') {
        /* Apply H = I - tau*v*v^T on the right: C := C*H
         * Compute w = C * v (column vector of length m)
         * Then C := C - tau * w * v^T
         */
        
        /* Allocate workspace for w */
        float *w = (float *)malloc((size_t)m * sizeof(float));
        if (w == NULL) {
            return;
        }
        
        /* Compute w = C * v
         * This is equivalent to: w[i] = sum_j C[i][j] * v[j]
         */
        for (int i = 0; i < m; i++) {
            w[i] = 0.0F;
            for (int j = 0; j < n; j++) {
                long idx_v = (long)j * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                w[i] += c[idx_c] * v[idx_v];
            }
        }
        
        /* Compute C := C - tau * w * v^T
         * C[i,j] := C[i,j] - tau * w[i] * v[j]
         */
        for (int i = 0; i < m; i++) {
            float wi = tau * w[i];
            for (int j = 0; j < n; j++) {
                long idx_v = (long)j * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                c[idx_c] -= wi * v[idx_v];
            }
        }
        
        free(w);
    }
}


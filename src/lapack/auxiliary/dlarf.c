#include <stdlib.h>
#include <fbr_export.h>

/**
 * DLARF - Apply an elementary reflector H to a general matrix C (double precision)
 *
 * Applies an elementary reflector H to a general m-by-n matrix C,
 * from either the left or the right. H is represented in the form:
 *   H = I - tau * v * v^T
 */
FBR_EXPORT void dlarf_ref(char side, char trans, int m, int n, const double *v, int incv,
               double tau, double *c, int ldc) {
    (void)trans;  /* Not used in this implementation */
    
    if (tau == 0.0) {
        return;  /* H = I, nothing to do */
    }

    if (side == 'L' || side == 'l') {
        double *w = (double *)malloc((size_t)n * sizeof(double));
        if (w == NULL) {
            return;
        }
        
        for (int j = 0; j < n; j++) {
            w[j] = 0.0;
            for (int i = 0; i < m; i++) {
                long idx_v = (long)i * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                w[j] += v[idx_v] * c[idx_c];
            }
        }
        
        for (int i = 0; i < m; i++) {
            long idx_v = (long)i * (long)incv;
            double vi = tau * v[idx_v];
            for (int j = 0; j < n; j++) {
                long idx_c = ((long)i * (long)ldc) + (long)j;
                c[idx_c] -= vi * w[j];
            }
        }
        
        free(w);
        
    } else if (side == 'R' || side == 'r') {
        double *w = (double *)malloc((size_t)m * sizeof(double));
        if (w == NULL) {
            return;
        }
        
        for (int i = 0; i < m; i++) {
            w[i] = 0.0;
            for (int j = 0; j < n; j++) {
                long idx_v = (long)j * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                w[i] += c[idx_c] * v[idx_v];
            }
        }
        
        for (int i = 0; i < m; i++) {
            double wi = tau * w[i];
            for (int j = 0; j < n; j++) {
                long idx_v = (long)j * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                c[idx_c] -= wi * v[idx_v];
            }
        }
        
        free(w);
    }
}


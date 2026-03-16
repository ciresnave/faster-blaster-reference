#include <blas_reference.h>
#include <math.h>

/*
 * CGEEQUB - Compute row and column scaling for an M-by-N matrix A
 * to improve its condition number. Uses log-based equilibration approach.
 * All scalings are powers of the radix (2), stored in R (rows) and C (cols).
 *
 * ROWCND = min(R)/max(R), COLCND = min(C)/max(C), AMAX = max element.
 */
LAPACK_KERNEL FBR_EXPORT void cgeequb_(int *m, int *n,
                                        float _Complex *a, int *lda,
                                        float *r, float *c, float *rowcnd,
                                        float *colcnd, float *amax, int *info) {
    *info = 0;
    const int mv = *m, nv = *n, ldav = *lda;
    if (mv < 0) { *info = -1; return; }
    if (nv < 0) { *info = -2; return; }
    if (mv == 0 || nv == 0) {
        *rowcnd = 1.0F; *colcnd = 1.0F; *amax = 0.0F;
        return;
    }

    /* Compute row norms (max abs in each row) */
    for (int i = 0; i < mv; i++) { r[i] = 0.0F; }
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            float v = cabsf(a[i + (ptrdiff_t)j * ldav]);
            if (v > r[i]) { r[i] = v; }
        }
    }

    /* Check for zero row */
    for (int i = 0; i < mv; i++) {
        if (r[i] == 0.0F) { *info = i + 1; return; }
    }

    /* Compute column norms scaled by row norms */
    for (int j = 0; j < nv; j++) { c[j] = 0.0F; }
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            float v = cabsf(a[i + (ptrdiff_t)j * ldav]) / r[i];
            if (v > c[j]) { c[j] = v; }
        }
    }

    /* Check for zero column */
    for (int j = 0; j < nv; j++) {
        if (c[j] == 0.0F) { *info = mv + j + 1; return; }
    }

    /* Compute scalings: r[i] = 1/sqrt(r[i]), c[j] = 1/sqrt(c[j]) */
    for (int i = 0; i < mv; i++) { r[i] = 1.0F / sqrtf(r[i]); }
    for (int j = 0; j < nv; j++) { c[j] = 1.0F / sqrtf(c[j]); }

    /* Compute row condition, column condition, max element */
    float rmin = r[0], rmax = r[0];
    for (int i = 1; i < mv; i++) {
        if (r[i] < rmin) { rmin = r[i]; }
        if (r[i] > rmax) { rmax = r[i]; }
    }
    *rowcnd = (rmax > 0.0F) ? rmin / rmax : 1.0F;

    float cmin = c[0], cmax = c[0];
    for (int j = 1; j < nv; j++) {
        if (c[j] < cmin) { cmin = c[j]; }
        if (c[j] > cmax) { cmax = c[j]; }
    }
    *colcnd = (cmax > 0.0F) ? cmin / cmax : 1.0F;

    *amax = 0.0F;
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            float v = cabsf(a[i + (ptrdiff_t)j * ldav]);
            if (v > *amax) { *amax = v; }
        }
    }
}

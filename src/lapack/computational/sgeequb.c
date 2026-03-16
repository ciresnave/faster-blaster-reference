#include <blas_reference.h>
#include <math.h>

/*
 * SGEEQUB - Compute row and column scalings for a real matrix A.
 * r[i] = 1/sqrt(max|A[i,*]|), c[j] = 1/sqrt(max|A[*,j]| after row scaling).
 */
LAPACK_KERNEL FBR_EXPORT void sgeequb_(int *m, int *n, float *a, int *lda,
                                        float *r, float *c, float *rowcnd, float *colcnd,
                                        float *amax, int *info) {
    const int mv   = *m;
    const int nv   = *n;
    const int ldav = *lda;
    *info = 0;

    if (mv <= 0 || nv <= 0) {
        *rowcnd = 1.0F;
        *colcnd = 1.0F;
        *amax   = 0.0F;
        return;
    }

    /* Compute row maximums */
    for (int i = 0; i < mv; i++) r[i] = 0.0F;
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            float val = fabsf(a[(size_t)j * (size_t)ldav + (size_t)i]);
            if (val > r[i]) r[i] = val;
        }
    }
    for (int i = 0; i < mv; i++) {
        if (r[i] <= 0.0F) { *info = i + 1; return; }
        r[i] = 1.0F / sqrtf(r[i]);
    }

    /* Compute column maximums after row scaling */
    for (int j = 0; j < nv; j++) c[j] = 0.0F;
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            float val = fabsf(a[(size_t)j * (size_t)ldav + (size_t)i]) * r[i];
            if (val > c[j]) c[j] = val;
        }
    }
    float amaxv = 0.0F;
    for (int j = 0; j < nv; j++) {
        if (c[j] > amaxv) amaxv = c[j];
    }
    *amax = amaxv;
    for (int j = 0; j < nv; j++) {
        if (c[j] <= 0.0F) { *info = mv + j + 1; return; }
        c[j] = 1.0F / sqrtf(c[j]);
    }

    float rmin = r[0], rmax = r[0];
    for (int i = 1; i < mv; i++) {
        if (r[i] < rmin) rmin = r[i];
        if (r[i] > rmax) rmax = r[i];
    }
    *rowcnd = (rmax > 0.0F ? rmin / rmax : 1.0F);

    float cmin = c[0], cmax = c[0];
    for (int j = 1; j < nv; j++) {
        if (c[j] < cmin) cmin = c[j];
        if (c[j] > cmax) cmax = c[j];
    }
    *colcnd = (cmax > 0.0F ? cmin / cmax : 1.0F);
}

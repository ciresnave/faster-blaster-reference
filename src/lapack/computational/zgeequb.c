#include <blas_reference.h>
#include <math.h>

/* ZGEEQUB - Row/column equilibration for double complex matrix A. */
LAPACK_KERNEL FBR_EXPORT void zgeequb_(int *m, int *n, double _Complex *a, int *lda,
                                        double *r, double *c, double *rowcnd,
                                        double *colcnd, double *amax, int *info) {
    const int mv   = *m;
    const int nv   = *n;
    const int ldav = *lda;
    *info = 0;
    if (mv <= 0 || nv <= 0) return;

    /* Row scaling: r[i] = 1/sqrt(max_j |A[i,j]|) */
    for (int i = 0; i < mv; i++) r[i] = 0.0;
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            double v = cabs(a[(size_t)j * (size_t)ldav + (size_t)i]);
            if (v > r[i]) r[i] = v;
        }
    }
    double gmx = 0.0, gmn = 1e300;
    for (int i = 0; i < mv; i++) {
        if (r[i] == 0.0) { *info = i + 1; return; }
        r[i] = 1.0 / sqrt(r[i]);
        if (r[i] < gmn) gmn = r[i];
        if (r[i] > gmx) gmx = r[i];
    }
    *rowcnd = (gmx > 0.0) ? gmn / gmx : 1.0;

    /* Col scaling after row scaling */
    for (int j = 0; j < nv; j++) c[j] = 0.0;
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            double v = r[i] * cabs(a[(size_t)j * (size_t)ldav + (size_t)i]);
            if (v > c[j]) c[j] = v;
        }
    }
    double cmx = 0.0, cmn = 1e300;
    *amax = 0.0;
    for (int j = 0; j < nv; j++) {
        if (c[j] == 0.0) { *info = mv + j + 1; return; }
        if (c[j] > *amax) *amax = c[j];
        c[j] = 1.0 / sqrt(c[j]);
        if (c[j] < cmn) cmn = c[j];
        if (c[j] > cmx) cmx = c[j];
    }
    *colcnd = (cmx > 0.0) ? cmn / cmx : 1.0;
}

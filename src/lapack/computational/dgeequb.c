#include <blas_reference.h>
#include <math.h>

/*
 * DGEEQUB - Row and column scaling for general matrix A to improve
 * conditioning. Computes scale factors r[i] and c[j] such that:
 *   r[i] * A[i,j] * c[j] is closer to unit scaling.
 */
LAPACK_KERNEL FBR_EXPORT void dgeequb_(int *m, int *n, double *a, int *lda,
                                        double *r, double *c,
                                        double *rowcnd, double *colcnd,
                                        double *amax, int *info) {
    *info = 0;
    const int mv = *m;
    const int nv = *n;
    const int ldav = *lda;

    if (mv <= 0 || nv <= 0) { *rowcnd = 1.0; *colcnd = 1.0; *amax = 0.0; return; }

    /* Row scaling: r[i] = 1 / sqrt(max_j |A[i,j]|) */
    double rmin = 1e308, rmax = 0.0;
    *amax = 0.0;
    for (int i = 0; i < mv; i++) {
        double row_max = 0.0;
        for (int j = 0; j < nv; j++) {
            double aij = fabs(a[(size_t)j * (size_t)ldav + (size_t)i]);
            if (aij > row_max) { row_max = aij; }
            if (aij > *amax) { *amax = aij; }
        }
        if (row_max == 0.0) { *info = i + 1; return; }
        r[i] = 1.0 / sqrt(row_max);
        if (r[i] > rmax) { rmax = r[i]; }
        if (r[i] < rmin || i == 0) { rmin = r[i]; }
    }
    *rowcnd = (rmax > 0.0) ? rmin / rmax : 1.0;

    /* Column scaling: c[j] = 1 / sqrt(max_i |r[i]*A[i,j]|) */
    double cmin = 1e308, cmax = 0.0;
    for (int j = 0; j < nv; j++) {
        double col_max = 0.0;
        for (int i = 0; i < mv; i++) {
            double aij = fabs(r[i] * a[(size_t)j * (size_t)ldav + (size_t)i]);
            if (aij > col_max) { col_max = aij; }
        }
        if (col_max == 0.0) { *info = mv + j + 1; return; }
        c[j] = 1.0 / sqrt(col_max);
        if (c[j] > cmax) { cmax = c[j]; }
        if (c[j] < cmin || j == 0) { cmin = c[j]; }
    }
    *colcnd = (cmax > 0.0) ? cmin / cmax : 1.0;
}

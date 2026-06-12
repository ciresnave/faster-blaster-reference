/* Generate Givens */
#include <blas_reference.h>

extern void slartg_(const float *f, const float *g, float *cs, float *sn, float *r);

LAPACK_KERNEL FBR_EXPORT void slargv_(const int *n, float *x, const int *incx, float *y, const int *incy, float *c,
                                      const int *incc, float *s, const int *incs) {
    int ix = 0;
    int iy = 0;
    int ic = 0;
    int is = 0;

    if (n == NULL || incx == NULL || incy == NULL || incc == NULL || incs == NULL) {
        return;
    }

    if (*n <= 0 || x == NULL || y == NULL || c == NULL || s == NULL) {
        return;
    }

    for (int i = 0; i < *n; ++i) {
        float r = 0.0F;
        slartg_(&x[ix], &y[iy], &c[ic], &s[is], &r);
        x[ix] = r;
        ix += *incx;
        iy += *incy;
        ic += *incc;
        is += *incs;
    }
}

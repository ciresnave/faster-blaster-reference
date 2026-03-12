#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* ZROT - Apply plane rotation to a pair of double-complex vectors
   zx := c*zx + s*zy
   zy := c*zy - conj(s)*zx  (where c is real) */

BLAS_L1_KERNEL
static inline void zrot_ref(int n, double _Complex *zx, int incx, double _Complex *zy, int incy, double c, double _Complex s) {
    if (n <= 0)
        return;
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            double _Complex temp = c * zx[i] + s * zy[i];
            zy[i] = c * zy[i] - conj(s) * zx[i];
            zx[i] = temp;
        }
    } else {
        int ix = (incx > 0) ? 0 : (1 - n) * incx;
        int iy = (incy > 0) ? 0 : (1 - n) * incy;
        for (int i = 0; i < n; i++) {
            double _Complex temp = c * zx[ix] + s * zy[iy];
            zy[iy] = c * zy[iy] - conj(s) * zx[ix];
            zx[ix] = temp;
            ix += incx;
            iy += incy;
        }
    }
}

/* CBLAS interface: cblas_zrot(N, ZX, INCX, ZY, INCY, C, S) */
FBR_EXPORT void cblas_zrot(int n, double _Complex *zx, int incx, double _Complex *zy, int incy, double c, double _Complex s) {
    zrot_ref(n, zx, incx, zy, incy, c, s);
}


FBR_EXPORT void zrot_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy, const double *c, const double _Complex *s) {
    zrot_ref(*n, zx, *incx, zy, *incy, *c, *s);
}

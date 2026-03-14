#include <blas_reference.h>

static int fb_abs_int(int value) {
    return (value < 0) ? -value : value;
}

BLAS_L1_KERNEL
FBR_EXPORT void saxpby(int n, float alpha, const float *x, int incx, float beta, float *y, int incy) {
    if (n <= 0) {
        return;
    }

    int ix = (incx > 0) ? 0 : (1 - n) * incx;
    int iy = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; i++) {
        y[iy] = (alpha * x[ix]) + (beta * y[iy]);
        ix += incx;
        iy += incy;
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy) {
    if (n <= 0) {
        return;
    }

    int ix = (incx > 0) ? 0 : (1 - n) * incx;
    int iy = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; i++) {
        y[iy] = (alpha * x[ix]) + (beta * y[iy]);
        ix += incx;
        iy += incy;
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void caxpby(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex beta, float _Complex *y,
            int incy) {
    if (n <= 0) {
        return;
    }

    int ix = (incx > 0) ? 0 : (1 - n) * incx;
    int iy = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; i++) {
        y[iy] = (alpha * x[ix]) + (beta * y[iy]);
        ix += incx;
        iy += incy;
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void zaxpby(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex beta, double _Complex *y,
            int incy) {
    if (n <= 0) {
        return;
    }

    int ix = (incx > 0) ? 0 : (1 - n) * incx;
    int iy = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; i++) {
        y[iy] = (alpha * x[ix]) + (beta * y[iy]);
        ix += incx;
        iy += incy;
    }
}

FBR_EXPORT void cblas_saxpby(int n, float alpha, const float *x, int incx, float beta, float *y, int incy) {
    saxpby(n, alpha, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy) {
    daxpby(n, alpha, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_caxpby(int n, const float _Complex *alpha, const float _Complex *x, int incx, const float _Complex *beta,
                  float _Complex *y, int incy) {
    caxpby(n, *alpha, x, incx, *beta, y, incy);
}

FBR_EXPORT void cblas_zaxpby(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                  const double _Complex *beta, double _Complex *y, int incy) {
    zaxpby(n, *alpha, x, incx, *beta, y, incy);
}

BLAS_L1_KERNEL
FBR_EXPORT void saxpy_batch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    long long step_x = (long long) n * (long long) fb_abs_int(incx);
    long long step_y = (long long) n * (long long) fb_abs_int(incy);

    for (int b = 0; b < batch_count; b++) {
        cblas_saxpy(n, alpha, x + ((long long)b * step_x), incx, y + ((long long)b * step_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void daxpy_batch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    long long step_x = (long long) n * (long long) fb_abs_int(incx);
    long long step_y = (long long) n * (long long) fb_abs_int(incy);

    for (int b = 0; b < batch_count; b++) {
        cblas_daxpy(n, alpha, x + ((long long)b * step_x), incx, y + ((long long)b * step_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void caxpy_batch(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy,
                 int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    long long step_x = (long long) n * (long long) fb_abs_int(incx);
    long long step_y = (long long) n * (long long) fb_abs_int(incy);

    for (int b = 0; b < batch_count; b++) {
        caxpy_ref(n, alpha, x + ((long long)b * step_x), incx, y + ((long long)b * step_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void zaxpy_batch(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy,
                 int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    long long step_x = (long long) n * (long long) fb_abs_int(incx);
    long long step_y = (long long) n * (long long) fb_abs_int(incy);

    for (int b = 0; b < batch_count; b++) {
        zaxpy_ref(n, alpha, x + ((long long)b * step_x), incx, y + ((long long)b * step_y), incy);
    }
}

FBR_EXPORT void cblas_saxpy_batch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count) {
    saxpy_batch(n, alpha, x, incx, y, incy, batch_count);
}

FBR_EXPORT void cblas_daxpy_batch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count) {
    daxpy_batch(n, alpha, x, incx, y, incy, batch_count);
}

FBR_EXPORT void cblas_caxpy_batch(int n, const float _Complex *alpha, const float _Complex *x, int incx, float _Complex *y,
                       int incy, int batch_count) {
    caxpy_batch(n, *alpha, x, incx, y, incy, batch_count);
}

FBR_EXPORT void cblas_zaxpy_batch(int n, const double _Complex *alpha, const double _Complex *x, int incx, double _Complex *y,
                       int incy, int batch_count) {
    zaxpy_batch(n, *alpha, x, incx, y, incy, batch_count);
}

BLAS_L1_KERNEL
FBR_EXPORT void saxpy_batch_strided(int n, float alpha, const float *x, int incx, long long stride_x, float *y, int incy,
                         long long stride_y, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    for (int b = 0; b < batch_count; b++) {
        cblas_saxpy(n, alpha, x + ((long long)b * stride_x), incx, y + ((long long)b * stride_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void daxpy_batch_strided(int n, double alpha, const double *x, int incx, long long stride_x, double *y, int incy,
                         long long stride_y, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    for (int b = 0; b < batch_count; b++) {
        cblas_daxpy(n, alpha, x + ((long long)b * stride_x), incx, y + ((long long)b * stride_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void caxpy_batch_strided(int n, float _Complex alpha, const float _Complex *x, int incx, long long stride_x,
                         float _Complex *y, int incy, long long stride_y, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    for (int b = 0; b < batch_count; b++) {
        caxpy_ref(n, alpha, x + ((long long)b * stride_x), incx, y + ((long long)b * stride_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void zaxpy_batch_strided(int n, double _Complex alpha, const double _Complex *x, int incx, long long stride_x,
                         double _Complex *y, int incy, long long stride_y, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    for (int b = 0; b < batch_count; b++) {
        zaxpy_ref(n, alpha, x + ((long long)b * stride_x), incx, y + ((long long)b * stride_y), incy);
    }
}

FBR_EXPORT void cblas_saxpy_batch_strided(int n, float alpha, const float *x, int incx, long long stride_x, float *y, int incy,
                               long long stride_y, int batch_count) {
    saxpy_batch_strided(n, alpha, x, incx, stride_x, y, incy, stride_y, batch_count);
}

FBR_EXPORT void cblas_daxpy_batch_strided(int n, double alpha, const double *x, int incx, long long stride_x, double *y,
                               int incy, long long stride_y, int batch_count) {
    daxpy_batch_strided(n, alpha, x, incx, stride_x, y, incy, stride_y, batch_count);
}

FBR_EXPORT void cblas_caxpy_batch_strided(int n, const float _Complex *alpha, const float _Complex *x, int incx,
                               long long stride_x, float _Complex *y, int incy, long long stride_y,
                               int batch_count) {
    caxpy_batch_strided(n, *alpha, x, incx, stride_x, y, incy, stride_y, batch_count);
}

FBR_EXPORT void cblas_zaxpy_batch_strided(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                               long long stride_x, double _Complex *y, int incy, long long stride_y,
                               int batch_count) {
    zaxpy_batch_strided(n, *alpha, x, incx, stride_x, y, incy, stride_y, batch_count);
}

BLAS_L1_KERNEL
FBR_EXPORT void scopy_batch(int n, const float *x, int incx, float *y, int incy, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    long long step_x = (long long) n * (long long) fb_abs_int(incx);
    long long step_y = (long long) n * (long long) fb_abs_int(incy);

    for (int b = 0; b < batch_count; b++) {
        cblas_scopy(n, x + ((long long)b * step_x), incx, y + ((long long)b * step_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void dcopy_batch(int n, const double *x, int incx, double *y, int incy, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    long long step_x = (long long) n * (long long) fb_abs_int(incx);
    long long step_y = (long long) n * (long long) fb_abs_int(incy);

    for (int b = 0; b < batch_count; b++) {
        cblas_dcopy(n, x + ((long long)b * step_x), incx, y + ((long long)b * step_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void ccopy_batch(int n, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    long long step_x = (long long) n * (long long) fb_abs_int(incx);
    long long step_y = (long long) n * (long long) fb_abs_int(incy);

    for (int b = 0; b < batch_count; b++) {
        cblas_ccopy(n, x + ((long long)b * step_x), incx, y + ((long long)b * step_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void zcopy_batch(int n, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    long long step_x = (long long) n * (long long) fb_abs_int(incx);
    long long step_y = (long long) n * (long long) fb_abs_int(incy);

    for (int b = 0; b < batch_count; b++) {
        cblas_zcopy(n, x + ((long long)b * step_x), incx, y + ((long long)b * step_y), incy);
    }
}

FBR_EXPORT void cblas_scopy_batch(int n, const float *x, int incx, float *y, int incy, int batch_count) {
    scopy_batch(n, x, incx, y, incy, batch_count);
}

FBR_EXPORT void cblas_dcopy_batch(int n, const double *x, int incx, double *y, int incy, int batch_count) {
    dcopy_batch(n, x, incx, y, incy, batch_count);
}

FBR_EXPORT void cblas_ccopy_batch(int n, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count) {
    ccopy_batch(n, x, incx, y, incy, batch_count);
}

FBR_EXPORT void cblas_zcopy_batch(int n, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count) {
    zcopy_batch(n, x, incx, y, incy, batch_count);
}

BLAS_L1_KERNEL
FBR_EXPORT void scopy_batch_strided(int n, const float *x, int incx, long long stride_x, float *y, int incy, long long stride_y,
                         int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    for (int b = 0; b < batch_count; b++) {
        cblas_scopy(n, x + ((long long)b * stride_x), incx, y + ((long long)b * stride_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void dcopy_batch_strided(int n, const double *x, int incx, long long stride_x, double *y, int incy,
                         long long stride_y, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    for (int b = 0; b < batch_count; b++) {
        cblas_dcopy(n, x + ((long long)b * stride_x), incx, y + ((long long)b * stride_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void ccopy_batch_strided(int n, const float _Complex *x, int incx, long long stride_x, float _Complex *y, int incy,
                         long long stride_y, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    for (int b = 0; b < batch_count; b++) {
        cblas_ccopy(n, x + ((long long)b * stride_x), incx, y + ((long long)b * stride_y), incy);
    }
}

BLAS_L1_KERNEL
FBR_EXPORT void zcopy_batch_strided(int n, const double _Complex *x, int incx, long long stride_x, double _Complex *y,
                         int incy, long long stride_y, int batch_count) {
    if (n <= 0 || batch_count <= 0) {
        return;
    }

    for (int b = 0; b < batch_count; b++) {
        cblas_zcopy(n, x + ((long long)b * stride_x), incx, y + ((long long)b * stride_y), incy);
    }
}

FBR_EXPORT void cblas_scopy_batch_strided(int n, const float *x, int incx, long long stride_x, float *y, int incy,
                               long long stride_y, int batch_count) {
    scopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);
}

FBR_EXPORT void cblas_dcopy_batch_strided(int n, const double *x, int incx, long long stride_x, double *y, int incy,
                               long long stride_y, int batch_count) {
    dcopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);
}

FBR_EXPORT void cblas_ccopy_batch_strided(int n, const float _Complex *x, int incx, long long stride_x, float _Complex *y,
                               int incy, long long stride_y, int batch_count) {
    ccopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);
}

FBR_EXPORT void cblas_zcopy_batch_strided(int n, const double _Complex *x, int incx, long long stride_x, double _Complex *y,
                               int incy, long long stride_y, int batch_count) {
    zcopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);
}
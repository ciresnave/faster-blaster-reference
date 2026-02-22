/**
 * @file srotm.c
 * @brief Reference implementation of SROTM (Single precision modified Givens rotation)
 *
 * SROTM: apply modified plane rotation
 *
 * Uses a modified rotation representation (more efficient for sparse operations)
 * The param array encodes the rotation parameters:
 *   param[0] = flag (-2, -1, 0, 1)
 *   param[1] = H11
 *   param[2] = H21
 *   param[3] = H12
 *   param[4] = H22
 */
#include <stddef.h>

#include <blas_reference.h>

/**
 * Single precision apply modified Givens rotation
 */
BLAS_L1_KERNEL
void srotm_ref(int n, float *x, int incx, float *y, int incy, const float *param) {
    if (n <= 0 || param == NULL) return;
    
    int flag = (int)param[0];
    float h11, h21, h12, h22;
    
    /* Extract rotation parameters based on flag */
    if (flag == -1) {
        /* Both H matrices stored: H = [[h11, h12], [h21, h22]] */
        h11 = param[1]; h21 = param[2];
        h12 = param[3]; h22 = param[4];
    } else if (flag == 0) {
        /* H = [[1, h12], [h21, 1]]: diagonal fixed at 1, off-diagonal stored */
        h11 = 1.0f; h12 = param[3];
        h21 = param[2]; h22 = 1.0f;
    } else if (flag == 1) {
        /* H = [[h11, 1], [-1, h22]]: off-diagonal fixed at +1/-1, diagonal stored */
        h11 = param[1]; h12 = 1.0f;
        h21 = -1.0f; h22 = param[4];
    } else {
        /* flag == -2: identity (no rotation) */
        return;
    }
    
    /* Apply rotation */
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            float temp = h11 * x[i] + h12 * y[i];
            y[i] = h21 * x[i] + h22 * y[i];
            x[i] = temp;
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            float temp = h11 * x[ix] + h12 * y[iy];
            y[iy] = h21 * x[ix] + h22 * y[iy];
            x[ix] = temp;
            ix += incx;
            iy += incy;
        }
    }
}
/**
 * Fortran-style wrapper for SROTM
 */
void srotm_(const int *n_ptr, float *x, const int *incx_ptr, float *y, const int *incy_ptr,
           const float *param) {
    srotm_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr, param);
}

/**
 * CBLAS-style wrapper for SROTM
 */
void cblas_srotm(int n, float *x, int incx, float *y, int incy, const float *param) {
    srotm_ref(n, x, incx, y, incy, param);
}
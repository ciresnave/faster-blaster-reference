/* dsdot - Double precision dot with single inputs */

double dsdot_(int *n, float *sx, int *incx, float *sy, int *incy) {
    int i, ix, iy;
    double sum = 0.0;
    
    if (*n <= 0) return 0.0;
    
    if (*incx == 1 && *incy == 1) {
        for (i = 0; i < *n; i++) {
            sum += (double)sx[i] * (double)sy[i];
        }
    } else {
        ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        for (i = 0; i < *n; i++) {
            sum += (double)sx[ix] * (double)sy[iy];
            ix += *incx;
            iy += *incy;
        }
    }
    return sum;
}


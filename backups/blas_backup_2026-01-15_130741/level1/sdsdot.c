/* sdsdot - Single precision dot with double accumulation */

float sdsdot_(int *n, float *sb, float *sx, int *incx, float *sy, int *incy) {
    int i, ix, iy;
    double sum = (double)(*sb);
    
    if (*n <= 0) return (float)sum;
    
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
    return (float)sum;
}


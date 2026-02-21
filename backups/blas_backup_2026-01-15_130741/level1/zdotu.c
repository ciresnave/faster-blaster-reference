/**
#include "blas_complex.h"
 * @file zdotu.c
 * @brief Reference implementation of ZDOTU (Complex double precision dot product, unconjugated)
 *
 * ZDOTU: sum = x^T * y (complex double, no conjugation)
 */
#include <blas_reference.h>

/**
 * Complex double precision multiplication
 */
static inline double_complex cmul_d(double_complex a, double_complex b) {
    return (double_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
/**
 * Complex double precision dot product (unconjugated)
 */
double_complex zdotu_ref(int n, const double_complex *x, int incx, const double_complex *y, int incy) {
    double _Complex result; __real__(result) = 0.0; __imag__(result) = 0.0;
    if (n <= 0) return result;
    
    double _Complex sum; __real__(sum) = 0.0; __imag__(sum) = 0.0;
    double _Complex corr_r; __real__(corr_r) = 0.0; __imag__(corr_r) = 0.0;
    double _Complex corr_i; __real__(corr_i) = 0.0; __imag__(corr_i) = 0.0;
    
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            double_complex prod = cmul_d(x[i], y[i]);
            
            double real_corr = __real__(prod) - __real__(corr_r);
            double real_t = __real__(sum) + real_corr;
            __real__(corr_r) = (real_t - __real__(sum)) - real_corr;
            __real__(sum) = real_t;
            
            double imag_corr = __imag__(prod) - __real__(corr_i);
            double imag_t = __imag__(sum) + imag_corr;
            __real__(corr_i) = (imag_t - __imag__(sum)) - imag_corr;
            __imag__(sum) = imag_t;
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            double_complex prod = cmul_d(x[ix], y[iy]);
            
            double real_corr = __real__(prod) - __real__(corr_r);
            double real_t = __real__(sum) + real_corr;
            __real__(corr_r) = (real_t - __real__(sum)) - real_corr;
            __real__(sum) = real_t;
            
            double imag_corr = __imag__(prod) - __real__(corr_i);
            double imag_t = __imag__(sum) + imag_corr;
            __real__(corr_i) = (imag_t - __imag__(sum)) - imag_corr;
            __imag__(sum) = imag_t;
            
            ix += incx;
            iy += incy;
        }
    }
    
    return sum;
}


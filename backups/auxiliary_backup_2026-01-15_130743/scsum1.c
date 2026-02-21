#include "blas_complex.h"
/**  * SCSUM1 - Sum of absolute values of complex vector (single precision)  * \
 * * PURPOSE:  * Takes the sum of the absolute values of a complex vector and  \
 * returns  * a single precision result.  */                                   \
#include "blas_complex.h" #include<math.h> float scsum1_(                      \
LAPACK_AUX
    int *n, float_complex *cx, int *incx){                                     \
    int nn = *n; int inc = *incx; float sum = 0.0f;                            \
    if (nn <= 0 || inc <= 0) return 0.0f;                                      \
    if (inc == 1){for (int i = 0; i < nn; i++){sum += cabsf(cx[i]);}} else {   \
        int ix = 0; for (int i = 0; i < nn; i++){sum += cabsf(cx[ix]);         \
                                                 ix += inc;}} return sum;}




#include "blas_complex.h"
/**  * DZSUM1 - Sum of absolute values of complex vector (double precision)  * \
 * * PURPOSE:  * Takes the sum of the absolute values of a complex vector and  \
 * returns  * a double precision result.  */                                   \
#include "blas_complex.h" #include<math.h> double dzsum1_(                     \
LAPACK_AUX
    int *n, double_complex *cx, int *incx){                                    \
    int nn = *n; int inc = *incx; double sum = 0.0;                            \
    if (nn <= 0 || inc <= 0) return 0.0;                                       \
    if (inc == 1){for (int i = 0; i < nn; i++){sum += cabs(cx[i]);}} else {    \
        int ix = 0; for (int i = 0; i < nn; i++){sum += cabs(cx[ix]);          \
                                                 ix += inc;}} return sum;}




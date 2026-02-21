#include "blas_complex.h"
/**  * ICMAX1 - Find index of element with maximum absolute value (complex)  * \
 * * PURPOSE:  * Finds the index of the element whose real part has maximum    \
 * absolute value.  */                                                         \
#include "blas_complex.h" #include<math.h> int icmax1_(                        \
LAPACK_AUX
    int *n, float_complex *cx, int *incx){                                     \
    int nn = *n; int inc = *incx; if (nn < 1 || inc <= 0) return 0;            \
    if (nn == 1) return 1; int imax = 1; float smax = fabsf(__real__(cx[0]));  \
    if (inc == 1){for (int i = 1; i < nn; i++){                                \
        float temp = fabsf(__real__(cx[i]));                                   \
        if (temp > smax){imax = i + 1; smax = temp;}}} else {                  \
        int ix = inc; for (int i = 1; i < nn; i++){                            \
            float temp = fabsf(__real__(cx[ix]));                              \
            if (temp > smax){imax = i + 1; smax = temp;} ix +=                 \
            inc;}} return imax;}




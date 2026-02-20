/* clacgv - Conjugate complex vector */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"
#include <math.h>

LAPACK_AUX void clacgv_(int *n, float _Complex *x, int *incx) {
    int nn = n ? *n : 0;
    int inc = incx ? *incx : 1;
    for (int i = 0; i < nn; i++) {
        float re = __real__(x[i * inc]);
        float im = __imag__(x[i * inc]);
        x[i * inc] = re - im * 1.0fi;  /* Manual conjugation */
    }
}

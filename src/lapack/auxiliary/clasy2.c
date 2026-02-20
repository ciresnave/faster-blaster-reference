#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clasy2_(float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *rt1,
                        float _Complex *rt2) {
    *rt1 = *a;
    *rt2 = *c;
}

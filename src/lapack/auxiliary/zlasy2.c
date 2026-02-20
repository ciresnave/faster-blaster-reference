#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlasy2_(double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *rt1,
                        double _Complex *rt2) {
    *rt1 = *a;
    *rt2 = *c;
}

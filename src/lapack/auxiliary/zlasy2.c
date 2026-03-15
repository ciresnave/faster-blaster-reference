#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlasy2_(double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *rt1,
                        double _Complex *rt2) {
    *rt1 = *a;
    *rt2 = *c;
}


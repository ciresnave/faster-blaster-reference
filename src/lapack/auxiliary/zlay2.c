#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlay2_(double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *rt1,
                       double _Complex *rt2) {
    double _Complex half_trace = (*a + *c) * 0.5;
    double _Complex d = (*a - *c) * 0.5;
    double _Complex disc = csqrt((d * d) + ((*b) * (*b)));
    *rt1 = half_trace + disc;
    *rt2 = half_trace - disc;
}


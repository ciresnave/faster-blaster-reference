#include "../test_common.h"

extern void pzher_(const char *uplo, int *n, double *alpha, const double _Complex *x, int *ix, int *jx, int *descx,
                   int *incx, double _Complex *a, int *ia, int *ja, int *desca);

static void assert_pzher_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHER_FN pzher_
#define SCALAPACK_PHER_LABEL "pzher"
#define SCALAPACK_PHER_TYPE double _Complex
#define SCALAPACK_PHER_REAL_TYPE double
#define SCALAPACK_PHER_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHER_REAL(value) creal(value)
#define SCALAPACK_PHER_IMAG(value) cimag(value)
#define SCALAPACK_PHER_CONJ(value) conj(value)
#define SCALAPACK_PHER_ASSERT_EQ(actual, expected, label) assert_pzher_eq((actual), (expected), (label))

#include "scalapack_pher_test_template.h"

#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgbtrf_matrix_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define GBTRF_FN zgbtrf_
#define GBTRF_LABEL "zgbtrf_"
#define GBTRF_MATRIX_TYPE double _Complex
#define GBTRF_MATRIX_VALUE(real_part, imag_part)                                                                       \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define GBTRF_ASSERT_MATRIX_EQ(actual, expected, label) assert_zgbtrf_matrix_eq((actual), (expected), (label))

#include "gbtrf_test_template.h"

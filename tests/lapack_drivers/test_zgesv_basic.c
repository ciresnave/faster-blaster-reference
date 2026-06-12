#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgesv_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define GESV_LABEL "zgesv_"
#define GESV_TYPE double _Complex
#define GESV_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define GESV_ASSERT_EQ(actual, expected, label) assert_zgesv_eq((actual), (expected), (label))
#define GESV_CALL(n, nrhs, a, lda, ipiv, b, ldb, info) zgesv_((n), (nrhs), (a), (lda), (ipiv), (b), (ldb), (info))

#include "gesv_test_template.h"

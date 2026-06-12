#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgesv_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define GESV_LABEL "cgesv_"
#define GESV_TYPE float _Complex
#define GESV_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define GESV_ASSERT_EQ(actual, expected, label) assert_cgesv_eq((actual), (expected), (label))
#define GESV_CALL(n, nrhs, a, lda, ipiv, b, ldb, info) cgesv_((n), (nrhs), (a), (lda), (ipiv), (b), (ldb), (info))

#include "gesv_test_template.h"

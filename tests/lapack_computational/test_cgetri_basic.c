#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgetri_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define GETRI_LABEL "cgetri"
#define GETRI_TYPE float _Complex
#define GETRI_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define GETRI_ASSERT_EQ(actual, expected, label) assert_cgetri_eq((actual), (expected), (label))
#define GETRI_GETRF_CALL(m, n, a, lda, ipiv, info) cgetrf_((m), (n), (a), (lda), (ipiv), (info))
#define GETRI_GETRI_CALL(n, a, lda, ipiv, work, lwork, info) cgetri_((n), (a), (lda), (ipiv), (work), (lwork), (info))

#include "getri_test_template.h"

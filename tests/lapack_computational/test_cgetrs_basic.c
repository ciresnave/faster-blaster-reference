#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgetrs_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define GETRS_LABEL "cgetrs_"
#define GETRS_TYPE float _Complex
#define GETRS_MAKE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define GETRS_ASSERT_EQ(actual, expected, label) assert_cgetrs_eq((actual), (expected), (label))
#define GETRS_ADJOINT(value) conjf(value)
#define GETRS_ADJOINT_TRANS 'C'
#define GETRF_CALL(m, n, a, lda, ipiv, info) cgetrf_((m), (n), (a), (lda), (ipiv), (info))
#define GETRS_CALL(trans, n, nrhs, a, lda, ipiv, b, ldb, info)                                                         \
    cgetrs_((trans), (n), (nrhs), (a), (lda), (ipiv), (b), (ldb), (info))

#include "getrs_test_template.h"

#include "../test_common.h"
#include <blas_reference.h>

#define GETRS_LABEL "sgetrs_"
#define GETRS_TYPE float
#define GETRS_MAKE(real_part, imag_part) ((float)(real_part))
#define GETRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GETRS_ADJOINT(value) (value)
#define GETRS_ADJOINT_TRANS 'T'
#define GETRF_CALL(m, n, a, lda, ipiv, info) sgetrf_((m), (n), (a), (lda), (ipiv), (info))
#define GETRS_CALL(trans, n, nrhs, a, lda, ipiv, b, ldb, info)                                                         \
    sgetrs_((trans), (n), (nrhs), (a), (lda), (ipiv), (b), (ldb), (info))

#include "getrs_test_template.h"

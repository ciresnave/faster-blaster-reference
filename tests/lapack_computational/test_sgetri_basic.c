#include "../test_common.h"
#include <blas_reference.h>

#define GETRI_LABEL "sgetri"
#define GETRI_TYPE float
#define GETRI_VALUE(real_part, imag_part) ((float)(real_part))
#define GETRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GETRI_GETRF_CALL(m, n, a, lda, ipiv, info) sgetrf_((m), (n), (a), (lda), (ipiv), (info))
#define GETRI_GETRI_CALL(n, a, lda, ipiv, work, lwork, info) sgetri_((n), (a), (lda), (ipiv), (work), (lwork), (info))

#include "getri_test_template.h"

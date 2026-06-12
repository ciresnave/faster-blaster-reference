#include "../test_common.h"
#include <blas_reference.h>

#define GESV_LABEL "sgesv_"
#define GESV_TYPE float
#define GESV_VALUE(real_part, imag_part) ((float)(real_part))
#define GESV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GESV_CALL(n, nrhs, a, lda, ipiv, b, ldb, info) sgesv_((n), (nrhs), (a), (lda), (ipiv), (b), (ldb), (info))

#include "gesv_test_template.h"


#include "../test_common.h"
#include <blas_reference.h>

#define GELS_LABEL "sgels"
#define GELS_TYPE float
#define GELS_VALUE(real_part, imag_part) ((float)(real_part))
#define GELS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GELS_CALL(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)                                                \
    sgels_((trans), (m), (n), (nrhs), (a), (lda), (b), (ldb), (work), (lwork), (info))

#include "gels_test_template.h"

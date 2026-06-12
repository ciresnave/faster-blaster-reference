
#include "../test_common.h"
#include <blas_reference.h>

#define GELS_LABEL "dgels"
#define GELS_TYPE double
#define GELS_VALUE(real_part, imag_part) ((double)(real_part))
#define GELS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GELS_CALL(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)                                                \
    dgels_((trans), (m), (n), (nrhs), (a), (lda), (b), (ldb), (work), (lwork), (info))

#include "gels_test_template.h"

#include "../test_common.h"
#include <blas_reference.h>

#define GESV_LABEL "dgesv_"
#define GESV_TYPE double
#define GESV_VALUE(real_part, imag_part) ((double)(real_part))
#define GESV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GESV_CALL(n, nrhs, a, lda, ipiv, b, ldb, info) dgesv_((n), (nrhs), (a), (lda), (ipiv), (b), (ldb), (info))

#include "gesv_test_template.h"

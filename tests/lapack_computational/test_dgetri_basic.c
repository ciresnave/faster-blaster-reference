#include "../test_common.h"
#include <blas_reference.h>

#define GETRI_LABEL "dgetri"
#define GETRI_TYPE double
#define GETRI_VALUE(real_part, imag_part) ((double)(real_part))
#define GETRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GETRI_GETRF_CALL(m, n, a, lda, ipiv, info) dgetrf_((m), (n), (a), (lda), (ipiv), (info))
#define GETRI_GETRI_CALL(n, a, lda, ipiv, work, lwork, info) dgetri_((n), (a), (lda), (ipiv), (work), (lwork), (info))

#include "getri_test_template.h"

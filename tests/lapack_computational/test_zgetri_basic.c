#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgetri_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define GETRI_LABEL "zgetri"
#define GETRI_TYPE double _Complex
#define GETRI_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define GETRI_ASSERT_EQ(actual, expected, label) assert_zgetri_eq((actual), (expected), (label))
#define GETRI_GETRF_CALL(m, n, a, lda, ipiv, info) zgetrf_((m), (n), (a), (lda), (ipiv), (info))
#define GETRI_GETRI_CALL(n, a, lda, ipiv, work, lwork, info) zgetri_((n), (a), (lda), (ipiv), (work), (lwork), (info))

#include "getri_test_template.h"

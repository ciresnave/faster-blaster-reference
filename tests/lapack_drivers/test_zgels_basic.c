
#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgels_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define GELS_LABEL "zgels"
#define GELS_TYPE double _Complex
#define GELS_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define GELS_ASSERT_EQ(actual, expected, label) assert_zgels_eq((actual), (expected), (label))
#define GELS_CALL(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)                                                \
    zgels_((trans), (m), (n), (nrhs), (a), (lda), (b), (ldb), (work), (lwork), (info))

#include "gels_test_template.h"

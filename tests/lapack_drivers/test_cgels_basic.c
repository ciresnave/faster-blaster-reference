
#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgels_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define GELS_LABEL "cgels"
#define GELS_TYPE float _Complex
#define GELS_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define GELS_ASSERT_EQ(actual, expected, label) assert_cgels_eq((actual), (expected), (label))
#define GELS_CALL(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)                                                \
    cgels_((trans), (m), (n), (nrhs), (a), (lda), (b), (ldb), (work), (lwork), (info))

#include "gels_test_template.h"

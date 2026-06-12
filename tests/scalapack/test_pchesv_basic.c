#include "../test_common.h"

extern void pchesv_(const char *uplo, int *n, int *nrhs, float _Complex *a,
                    int *ia, int *ja, int *desca, int *ipiv,
                    float _Complex *b, int *ib, int *jb, int *descb,
                    float _Complex *work, int *lwork, int *info);

static void assert_pchesv_eq(float _Complex actual, float _Complex expected,
                             const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PHESV_FN pchesv_
#define SCALAPACK_PHESV_LABEL "pchesv"
#define SCALAPACK_PHESV_TYPE float _Complex
#define SCALAPACK_PHESV_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHESV_ASSERT_EQ(actual, expected, label) \
    assert_pchesv_eq((actual), (expected), (label))

#include "scalapack_phesv_test_template.h"
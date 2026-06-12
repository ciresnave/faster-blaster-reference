#include "../test_common.h"

extern void cungql_(int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pcungql_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
                     const float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pcungql_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PUNGQL_FN pcungql_
#define SCALAPACK_PUNGQL_DIRECT_FN cungql_
#define SCALAPACK_PUNGQL_LABEL "pcungql"
#define SCALAPACK_PUNGQL_VALUE_TYPE float _Complex
#define SCALAPACK_PUNGQL_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PUNGQL_ASSERT_EQ(actual, expected, label) \
    assert_pcungql_eq((actual), (expected), (label))

#include "scalapack_pungql_test_template.h"

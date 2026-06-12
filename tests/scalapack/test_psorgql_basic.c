#include "../test_common.h"

extern void sorgql_(int *m, int *n, int *k, float *a, int *lda,
                    const float *tau, float *work, int *lwork, int *info);
extern void psorgql_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                     const float *tau, float *work, int *lwork, int *info);

static void assert_psorgql_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PUNGQL_FN psorgql_
#define SCALAPACK_PUNGQL_DIRECT_FN sorgql_
#define SCALAPACK_PUNGQL_LABEL "psorgql"
#define SCALAPACK_PUNGQL_VALUE_TYPE float
#define SCALAPACK_PUNGQL_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PUNGQL_ASSERT_EQ(actual, expected, label) assert_psorgql_eq((actual), (expected), (label))

#include "scalapack_pungql_test_template.h"
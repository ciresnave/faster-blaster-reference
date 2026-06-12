#include "../test_common.h"

extern void sormql_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda,
                    const float *tau, float *c, int *ldc, float *work, int *lwork, int *info);
extern void psormql_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia,
                     int *ja, int *desca, const float *tau, float *c, int *ic, int *jc,
                     int *descc, float *work, int *lwork, int *info);

static void assert_psormql_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PUNMQL_FN psormql_
#define SCALAPACK_PUNMQL_DIRECT_FN sormql_
#define SCALAPACK_PUNMQL_LABEL "psormql"
#define SCALAPACK_PUNMQL_VALUE_TYPE float
#define SCALAPACK_PUNMQL_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PUNMQL_ASSERT_EQ(actual, expected, label) assert_psormql_eq((actual), (expected), (label))

#include "scalapack_punmql_test_template.h"
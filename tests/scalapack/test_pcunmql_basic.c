#include "../test_common.h"

extern void cunmql_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                    const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                    int *info);
extern void pcunmql_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a, int *ia,
                     int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc,
                     int *descc, float _Complex *work, int *lwork, int *info);

static void assert_pcunmql_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PUNMQL_FN pcunmql_
#define SCALAPACK_PUNMQL_DIRECT_FN cunmql_
#define SCALAPACK_PUNMQL_LABEL "pcunmql"
#define SCALAPACK_PUNMQL_VALUE_TYPE float _Complex
#define SCALAPACK_PUNMQL_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PUNMQL_ASSERT_EQ(actual, expected, label) \
    assert_pcunmql_eq((actual), (expected), (label))

#include "scalapack_punmql_test_template.h"

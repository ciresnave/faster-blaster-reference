#include "../test_common.h"

extern void dormql_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda,
                    const double *tau, double *c, int *ldc, double *work, int *lwork, int *info);
extern void pdormql_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc,
                     int *descc, double *work, int *lwork, int *info);

static void assert_pdormql_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PUNMQL_FN pdormql_
#define SCALAPACK_PUNMQL_DIRECT_FN dormql_
#define SCALAPACK_PUNMQL_LABEL "pdormql"
#define SCALAPACK_PUNMQL_VALUE_TYPE double
#define SCALAPACK_PUNMQL_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PUNMQL_ASSERT_EQ(actual, expected, label) assert_pdormql_eq((actual), (expected), (label))

#include "scalapack_punmql_test_template.h"
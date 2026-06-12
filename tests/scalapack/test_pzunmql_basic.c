#include "../test_common.h"

extern void zunmql_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                    int *info);
extern void pzunmql_(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a,
                     int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic,
                     int *jc, int *descc, double _Complex *work, int *lwork, int *info);

static void assert_pzunmql_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PUNMQL_FN pzunmql_
#define SCALAPACK_PUNMQL_DIRECT_FN zunmql_
#define SCALAPACK_PUNMQL_LABEL "pzunmql"
#define SCALAPACK_PUNMQL_VALUE_TYPE double _Complex
#define SCALAPACK_PUNMQL_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PUNMQL_ASSERT_EQ(actual, expected, label) \
    assert_pzunmql_eq((actual), (expected), (label))

#include "scalapack_punmql_test_template.h"

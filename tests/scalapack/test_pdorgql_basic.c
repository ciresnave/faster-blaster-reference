#include "../test_common.h"

extern void dorgql_(int *m, int *n, int *k, double *a, int *lda,
                    const double *tau, double *work, int *lwork, int *info);
extern void pdorgql_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                     const double *tau, double *work, int *lwork, int *info);

static void assert_pdorgql_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PUNGQL_FN pdorgql_
#define SCALAPACK_PUNGQL_DIRECT_FN dorgql_
#define SCALAPACK_PUNGQL_LABEL "pdorgql"
#define SCALAPACK_PUNGQL_VALUE_TYPE double
#define SCALAPACK_PUNGQL_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PUNGQL_ASSERT_EQ(actual, expected, label) assert_pdorgql_eq((actual), (expected), (label))

#include "scalapack_pungql_test_template.h"
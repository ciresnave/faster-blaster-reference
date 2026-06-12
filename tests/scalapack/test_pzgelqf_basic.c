#include "../test_common.h"

extern void pzgelqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void assert_pzgelqf_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzgelqf_query_work(double _Complex actual, const char *label) {
    ASSERT_TRUE(creal(actual) >= 1.0, label);
}

#define SCALAPACK_PGELQF_LABEL "pzgelqf"
#define SCALAPACK_PGELQF_TYPE double _Complex
#define SCALAPACK_PGELQF_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGELQF_ASSERT_EQ(actual, expected, label) assert_pzgelqf_eq((actual), (expected), (label))
#define SCALAPACK_PGELQF_ASSERT_QUERY_WORK(actual, label) assert_pzgelqf_query_work((actual), (label))
#define SCALAPACK_PGELQF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    pzgelqf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgelqf_test_template.h"

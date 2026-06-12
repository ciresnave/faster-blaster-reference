#include "../test_common.h"

extern void pzgeqlf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void assert_pzgeqlf_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzgeqlf_query_work(double _Complex actual, const char *label) {
    ASSERT_TRUE(creal(actual) >= 1.0, label);
}

#define SCALAPACK_PGEQLF_LABEL "pzgeqlf"
#define SCALAPACK_PGEQLF_TYPE double _Complex
#define SCALAPACK_PGEQLF_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGEQLF_ASSERT_EQ(actual, expected, label) assert_pzgeqlf_eq((actual), (expected), (label))
#define SCALAPACK_PGEQLF_ASSERT_QUERY_WORK(actual, label) assert_pzgeqlf_query_work((actual), (label))
#define SCALAPACK_PGEQLF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    pzgeqlf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgeqlf_test_template.h"

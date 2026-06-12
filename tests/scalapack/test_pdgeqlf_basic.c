#include "../test_common.h"

extern void pdgeqlf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
                     double *tau, double *work, int *lwork, int *info);

static void assert_pdgeqlf_query_work(double actual, const char *label) {
    ASSERT_TRUE(actual >= 1.0, label);
}

#define SCALAPACK_PGEQLF_LABEL "pdgeqlf"
#define SCALAPACK_PGEQLF_TYPE double
#define SCALAPACK_PGEQLF_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGEQLF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGEQLF_ASSERT_QUERY_WORK(actual, label) assert_pdgeqlf_query_work((actual), (label))
#define SCALAPACK_PGEQLF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    pdgeqlf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgeqlf_test_template.h"

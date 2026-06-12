#include "../test_common.h"

extern void pdgelqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
                     double *tau, double *work, int *lwork, int *info);

static void assert_pdgelqf_query_work(double actual, const char *label) {
    ASSERT_TRUE(actual >= 1.0, label);
}

#define SCALAPACK_PGELQF_LABEL "pdgelqf"
#define SCALAPACK_PGELQF_TYPE double
#define SCALAPACK_PGELQF_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGELQF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGELQF_ASSERT_QUERY_WORK(actual, label) assert_pdgelqf_query_work((actual), (label))
#define SCALAPACK_PGELQF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    pdgelqf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgelqf_test_template.h"

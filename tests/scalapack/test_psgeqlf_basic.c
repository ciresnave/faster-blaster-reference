#include "../test_common.h"

extern void psgeqlf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
                     float *tau, float *work, int *lwork, int *info);

static void assert_psgeqlf_query_work(float actual, const char *label) {
    ASSERT_TRUE(actual >= 1.0F, label);
}

#define SCALAPACK_PGEQLF_LABEL "psgeqlf"
#define SCALAPACK_PGEQLF_TYPE float
#define SCALAPACK_PGEQLF_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGEQLF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PGEQLF_ASSERT_QUERY_WORK(actual, label) assert_psgeqlf_query_work((actual), (label))
#define SCALAPACK_PGEQLF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    psgeqlf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgeqlf_test_template.h"

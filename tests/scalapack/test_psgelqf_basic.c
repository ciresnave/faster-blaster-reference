#include "../test_common.h"

extern void psgelqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
                     float *tau, float *work, int *lwork, int *info);

static void assert_psgelqf_query_work(float actual, const char *label) {
    ASSERT_TRUE(actual >= 1.0F, label);
}

#define SCALAPACK_PGELQF_LABEL "psgelqf"
#define SCALAPACK_PGELQF_TYPE float
#define SCALAPACK_PGELQF_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGELQF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PGELQF_ASSERT_QUERY_WORK(actual, label) assert_psgelqf_query_work((actual), (label))
#define SCALAPACK_PGELQF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    psgelqf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgelqf_test_template.h"

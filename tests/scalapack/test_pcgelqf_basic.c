#include "../test_common.h"

extern void pcgelqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pcgelqf_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

static void assert_pcgelqf_query_work(float _Complex actual, const char *label) {
    ASSERT_TRUE(crealf(actual) >= 1.0F, label);
}

#define SCALAPACK_PGELQF_LABEL "pcgelqf"
#define SCALAPACK_PGELQF_TYPE float _Complex
#define SCALAPACK_PGELQF_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGELQF_ASSERT_EQ(actual, expected, label) assert_pcgelqf_eq((actual), (expected), (label))
#define SCALAPACK_PGELQF_ASSERT_QUERY_WORK(actual, label) assert_pcgelqf_query_work((actual), (label))
#define SCALAPACK_PGELQF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    pcgelqf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgelqf_test_template.h"

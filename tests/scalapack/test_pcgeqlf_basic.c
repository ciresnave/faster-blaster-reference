#include "../test_common.h"

extern void pcgeqlf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pcgeqlf_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

static void assert_pcgeqlf_query_work(float _Complex actual, const char *label) {
    ASSERT_TRUE(crealf(actual) >= 1.0F, label);
}

#define SCALAPACK_PGEQLF_LABEL "pcgeqlf"
#define SCALAPACK_PGEQLF_TYPE float _Complex
#define SCALAPACK_PGEQLF_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGEQLF_ASSERT_EQ(actual, expected, label) assert_pcgeqlf_eq((actual), (expected), (label))
#define SCALAPACK_PGEQLF_ASSERT_QUERY_WORK(actual, label) assert_pcgeqlf_query_work((actual), (label))
#define SCALAPACK_PGEQLF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    pcgeqlf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgeqlf_test_template.h"

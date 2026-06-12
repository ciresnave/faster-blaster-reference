#include "../test_common.h"

extern void pcgerqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pcgerqf_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

static void assert_pcgerqf_query_work(float _Complex actual, const char *label) {
    ASSERT_TRUE(crealf(actual) >= 1.0F, label);
}

#define SCALAPACK_PGERQF_LABEL "pcgerqf"
#define SCALAPACK_PGERQF_TYPE float _Complex
#define SCALAPACK_PGERQF_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGERQF_ASSERT_EQ(actual, expected, label) assert_pcgerqf_eq((actual), (expected), (label))
#define SCALAPACK_PGERQF_ASSERT_QUERY_WORK(actual, label) assert_pcgerqf_query_work((actual), (label))
#define SCALAPACK_PGERQF_CALL(m, n, a, ia, ja, desca, tau, work, lwork, info) \
    pcgerqf_((m), (n), (a), (ia), (ja), (desca), (tau), (work), (lwork), (info))

#include "scalapack_pgerqf_test_template.h"

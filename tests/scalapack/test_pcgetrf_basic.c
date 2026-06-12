#include "../test_common.h"

extern void pcgetrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);

static void assert_pcgetrf_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PGETRF_LABEL "pcgetrf"
#define SCALAPACK_PGETRF_TYPE float _Complex
#define SCALAPACK_PGETRF_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGETRF_ASSERT_EQ(actual, expected, label) assert_pcgetrf_eq((actual), (expected), (label))
#define SCALAPACK_PGETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) \
    pcgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))

#include "scalapack_pgetrf_test_template.h"

#include "../test_common.h"

extern void psgetrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info);

#define SCALAPACK_PGETRF_LABEL "psgetrf"
#define SCALAPACK_PGETRF_TYPE float
#define SCALAPACK_PGETRF_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGETRF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define SCALAPACK_PGETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) \
    psgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))

#include "scalapack_pgetrf_test_template.h"

#include "../test_common.h"

extern void pdgetrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info);

#define SCALAPACK_PGETRF_LABEL "pdgetrf"
#define SCALAPACK_PGETRF_TYPE double
#define SCALAPACK_PGETRF_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGETRF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) \
    pdgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))

#include "scalapack_pgetrf_test_template.h"

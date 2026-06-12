#include "../test_common.h"

extern void pzgetrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);

static void assert_pzgetrf_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGETRF_LABEL "pzgetrf"
#define SCALAPACK_PGETRF_TYPE double _Complex
#define SCALAPACK_PGETRF_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGETRF_ASSERT_EQ(actual, expected, label) assert_pzgetrf_eq((actual), (expected), (label))
#define SCALAPACK_PGETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) \
    pzgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))

#include "scalapack_pgetrf_test_template.h"

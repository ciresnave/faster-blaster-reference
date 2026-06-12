#include "../test_common.h"

extern void pzgetrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pzgetri_(int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *work, int *lwork, int *iwork, int *liwork, int *info);

static void assert_pzgetri_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGETRI_LABEL "pzgetri"
#define SCALAPACK_PGETRI_TYPE double _Complex
#define SCALAPACK_PGETRI_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGETRI_ASSERT_EQ(actual, expected, label) assert_pzgetri_eq((actual), (expected), (label))
#define SCALAPACK_PGETRI_GETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) pzgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))
#define SCALAPACK_PGETRI_CALL(n, a, ia, ja, desca, ipiv, work, lwork, iwork, liwork, info) pzgetri_((n), (a), (ia), (ja), (desca), (ipiv), (work), (lwork), (iwork), (liwork), (info))

#include "scalapack_pgetri_test_template.h"

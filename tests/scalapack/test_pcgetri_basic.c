#include "../test_common.h"

extern void pcgetrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pcgetri_(int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *work, int *lwork, int *iwork, int *liwork, int *info);

static void assert_pcgetri_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PGETRI_LABEL "pcgetri"
#define SCALAPACK_PGETRI_TYPE float _Complex
#define SCALAPACK_PGETRI_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGETRI_ASSERT_EQ(actual, expected, label) assert_pcgetri_eq((actual), (expected), (label))
#define SCALAPACK_PGETRI_GETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) pcgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))
#define SCALAPACK_PGETRI_CALL(n, a, ia, ja, desca, ipiv, work, lwork, iwork, liwork, info) pcgetri_((n), (a), (ia), (ja), (desca), (ipiv), (work), (lwork), (iwork), (liwork), (info))

#include "scalapack_pgetri_test_template.h"

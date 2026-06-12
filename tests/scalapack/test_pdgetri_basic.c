#include "../test_common.h"

extern void pdgetrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pdgetri_(int *n, double *a, int *ia, int *ja, int *desca, int *ipiv,
                     double *work, int *lwork, int *iwork, int *liwork, int *info);

#define SCALAPACK_PGETRI_LABEL "pdgetri"
#define SCALAPACK_PGETRI_TYPE double
#define SCALAPACK_PGETRI_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGETRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGETRI_GETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) pdgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))
#define SCALAPACK_PGETRI_CALL(n, a, ia, ja, desca, ipiv, work, lwork, iwork, liwork, info) pdgetri_((n), (a), (ia), (ja), (desca), (ipiv), (work), (lwork), (iwork), (liwork), (info))

#include "scalapack_pgetri_test_template.h"

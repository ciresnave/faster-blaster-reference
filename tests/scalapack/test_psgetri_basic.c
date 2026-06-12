#include "../test_common.h"

extern void psgetrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void psgetri_(int *n, float *a, int *ia, int *ja, int *desca, int *ipiv,
                     float *work, int *lwork, int *iwork, int *liwork, int *info);

#define SCALAPACK_PGETRI_LABEL "psgetri"
#define SCALAPACK_PGETRI_TYPE float
#define SCALAPACK_PGETRI_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGETRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define SCALAPACK_PGETRI_GETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) psgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))
#define SCALAPACK_PGETRI_CALL(n, a, ia, ja, desca, ipiv, work, lwork, iwork, liwork, info) psgetri_((n), (a), (ia), (ja), (desca), (ipiv), (work), (lwork), (iwork), (liwork), (info))

#include "scalapack_pgetri_test_template.h"

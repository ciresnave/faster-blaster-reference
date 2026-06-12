#include "../test_common.h"

extern void psgetrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void psgetrs_(const char *trans, int *n, int *nrhs,
                     const float *a, int *ia, int *ja, int *desca, int *ipiv,
                     float *b, int *ib, int *jb, int *descb, int *info);

#define PGETRS_LABEL "psgetrs"
#define PGETRS_TYPE float
#define PGETRS_MAKE(real_part, imag_part) ((float)(real_part))
#define PGETRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define PGETRS_ADJOINT(value) (value)
#define PGETRS_ADJOINT_TRANS 'T'
#define PGETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) \
    psgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))
#define PGETRS_CALL(trans, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info) \
    psgetrs_((trans), (n), (nrhs), (a), (ia), (ja), (desca), (ipiv), (b), (ib), (jb), (descb), (info))

#include "scalapack_pgetrs_test_template.h"

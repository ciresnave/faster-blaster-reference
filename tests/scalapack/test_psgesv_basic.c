#include "../test_common.h"

extern void psgesv_(int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv,
                    float *b, int *ib, int *jb, int *descb, int *info);

#define SCALAPACK_PGESV_LABEL "psgesv"
#define SCALAPACK_PGESV_TYPE float
#define SCALAPACK_PGESV_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGESV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define SCALAPACK_PGESV_CALL(n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info) \
    psgesv_((n), (nrhs), (a), (ia), (ja), (desca), (ipiv), (b), (ib), (jb), (descb), (info))

#include "scalapack_pgesv_test_template.h"
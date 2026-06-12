#include "../test_common.h"

extern void psgels_(const char *trans, int *m, int *n, int *nrhs,
                    float *a, int *ia, int *ja, int *desca,
                    float *b, int *ib, int *jb, int *descb,
                    float *work, int *lwork, int *info);

#define SCALAPACK_PGELS_LABEL "psgels"
#define SCALAPACK_PGELS_TYPE float
#define SCALAPACK_PGELS_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGELS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define SCALAPACK_PGELS_CALL(trans, m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, work, lwork, info) \
    psgels_((trans), (m), (n), (nrhs), (a), (ia), (ja), (desca), (b), (ib), (jb), (descb), (work), (lwork), (info))

#include "scalapack_pgels_test_template.h"
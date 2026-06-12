#include "../test_common.h"

extern void sorgqr_(int *m, int *n, int *k, float *a, int *lda,
                    const float *tau, float *work, int *lwork, int *info);
extern void psorgqr_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
                     const float *tau, float *work, int *lwork, int *info);

#define SCALAPACK_PUNGQR_FN psorgqr_
#define SCALAPACK_PUNGQR_DIRECT_FN sorgqr_
#define SCALAPACK_PUNGQR_LABEL "psorgqr"
#define SCALAPACK_PUNGQR_VALUE_TYPE float
#define SCALAPACK_PUNGQR_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PUNGQR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pungqr_test_template.h"
#include "../test_common.h"

extern void sgehrd_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau,
                    float *work, int *lwork, int *info);
extern void psgehrd_(int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca,
                     float *tau, float *work, int *lwork, int *info);

#define SCALAPACK_PGEHRD_FN psgehrd_
#define SCALAPACK_PGEHRD_DIRECT_FN sgehrd_
#define SCALAPACK_PGEHRD_LABEL "psgehrd"
#define SCALAPACK_PGEHRD_TYPE float
#define SCALAPACK_PGEHRD_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGEHRD_ASSERT_COMPLEX_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pgehrd_test_template.h"
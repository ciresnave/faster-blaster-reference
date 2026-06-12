#include "../test_common.h"

extern void pssyequb_(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca,
                      float *s, float *scond, float *amax, float *work, int *info);

#define SCALAPACK_PSYEQUB_FN pssyequb_
#define SCALAPACK_PSYEQUB_LABEL "pssyequb"
#define SCALAPACK_PSYEQUB_REAL_TYPE float
#define SCALAPACK_PSYEQUB_VALUE(value) value##F
#define SCALAPACK_PSYEQUB_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_psyequb_real_test_template.h"

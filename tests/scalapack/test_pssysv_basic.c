#include "../test_common.h"

extern void pssysv_(const char *uplo, int *n, int *nrhs, float *a,
                    int *ia, int *ja, int *desca, int *ipiv,
                    float *b, int *ib, int *jb, int *descb,
                    float *work, int *lwork, int *info);

static void assert_pssysv_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PSYSV_FN pssysv_
#define SCALAPACK_PSYSV_LABEL "pssysv"
#define SCALAPACK_PSYSV_TYPE float
#define SCALAPACK_PSYSV_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PSYSV_ASSERT_EQ(actual, expected, label) assert_pssysv_eq((actual), (expected), (label))

#include "scalapack_psysv_test_template.h"
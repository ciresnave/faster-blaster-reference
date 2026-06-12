#include "../test_common.h"

extern void psposv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
                    float *b, int *ib, int *jb, int *descb, int *info);

static void assert_psposv_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPOSV_FN psposv_
#define SCALAPACK_PPOSV_LABEL "psposv"
#define SCALAPACK_PPOSV_TYPE float
#define SCALAPACK_PPOSV_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOSV_ASSERT_EQ(actual, expected, label) assert_psposv_eq((actual), (expected), (label))

#include "scalapack_pposv_test_template.h"
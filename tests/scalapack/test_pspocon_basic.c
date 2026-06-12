#include "../test_common.h"

extern void pspocon_(const char *uplo, int *n,
                     const float *a, int *ia, int *ja, int *desca,
                     float *anorm, float *rcond,
                     float *work, int *lwork, int *iwork, int *liwork, int *info);

static void assert_pspocon_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPOCON_FN pspocon_
#define SCALAPACK_PPOCON_LABEL "pspocon"
#define SCALAPACK_PPOCON_TYPE float
#define SCALAPACK_PPOCON_WORK_TYPE float
#define SCALAPACK_PPOCON_AUX_TYPE int
#define SCALAPACK_PPOCON_REAL_TYPE float
#define SCALAPACK_PPOCON_REAL_VALUE(value) value##F
#define SCALAPACK_PPOCON_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOCON_ASSERT_EQ(actual, expected, label) assert_pspocon_eq((actual), (expected), (label))
#define SCALAPACK_PPOCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PPOCON_CALL(...) pspocon_(__VA_ARGS__)

#include "scalapack_ppocon_test_template.h"

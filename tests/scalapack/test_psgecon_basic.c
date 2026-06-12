#include "../test_common.h"

extern void psgecon_(const char *norm, int *n,
                     const float *a, int *ia, int *ja, int *desca,
                     float *anorm, float *rcond,
                     float *work, int *lwork, int *iwork, int *liwork, int *info);

static void assert_psgecon_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PGECON_LABEL "psgecon"
#define SCALAPACK_PGECON_TYPE float
#define SCALAPACK_PGECON_WORK_TYPE float
#define SCALAPACK_PGECON_AUX_TYPE int
#define SCALAPACK_PGECON_REAL_TYPE float
#define SCALAPACK_PGECON_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGECON_REAL_VALUE(value) value##F
#define SCALAPACK_PGECON_ASSERT_EQ(actual, expected, label) assert_psgecon_eq((actual), (expected), (label))
#define SCALAPACK_PGECON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PGECON_CALL(...) psgecon_(__VA_ARGS__)

#include "scalapack_pgecon_test_template.h"

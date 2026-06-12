#include "../test_common.h"

extern void pcpocon_(const char *uplo, int *n,
                     const float _Complex *a, int *ia, int *ja, int *desca,
                     float *anorm, float *rcond,
                     float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);

static void assert_pcpocon_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PPOCON_FN pcpocon_
#define SCALAPACK_PPOCON_LABEL "pcpocon"
#define SCALAPACK_PPOCON_TYPE float _Complex
#define SCALAPACK_PPOCON_WORK_TYPE float _Complex
#define SCALAPACK_PPOCON_AUX_TYPE float
#define SCALAPACK_PPOCON_REAL_TYPE float
#define SCALAPACK_PPOCON_REAL_VALUE(value) value##F
#define SCALAPACK_PPOCON_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PPOCON_ASSERT_EQ(actual, expected, label) assert_pcpocon_eq((actual), (expected), (label))
#define SCALAPACK_PPOCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PPOCON_CALL(...) pcpocon_(__VA_ARGS__)

#include "scalapack_ppocon_test_template.h"

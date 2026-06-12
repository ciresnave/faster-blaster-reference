#include "../test_common.h"

extern void pcgecon_(const char *norm, int *n,
                     const float _Complex *a, int *ia, int *ja, int *desca,
                     float *anorm, float *rcond,
                     float _Complex *work, int *lwork, float *rwork, int *info);

static void assert_pcgecon_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PGECON_LABEL "pcgecon"
#define SCALAPACK_PGECON_TYPE float _Complex
#define SCALAPACK_PGECON_WORK_TYPE float _Complex
#define SCALAPACK_PGECON_AUX_TYPE float
#define SCALAPACK_PGECON_REAL_TYPE float
#define SCALAPACK_PGECON_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGECON_REAL_VALUE(value) ((float)(value))
#define SCALAPACK_PGECON_ASSERT_EQ(actual, expected, label) assert_pcgecon_eq((actual), (expected), (label))
#define SCALAPACK_PGECON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PGECON_CALL(norm, n, a, ia, ja, desca, anorm, rcond, work, lwork, aux, laux, info) \
    pcgecon_((norm), (n), (a), (ia), (ja), (desca), (anorm), (rcond), (work), (lwork), (aux), (info))

#include "scalapack_pgecon_test_template.h"

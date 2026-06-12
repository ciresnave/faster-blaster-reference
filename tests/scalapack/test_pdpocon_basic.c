#include "../test_common.h"

extern void pdpocon_(const char *uplo, int *n,
                     const double *a, int *ia, int *ja, int *desca,
                     double *anorm, double *rcond,
                     double *work, int *lwork, int *iwork, int *liwork, int *info);

static void assert_pdpocon_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPOCON_FN pdpocon_
#define SCALAPACK_PPOCON_LABEL "pdpocon"
#define SCALAPACK_PPOCON_TYPE double
#define SCALAPACK_PPOCON_WORK_TYPE double
#define SCALAPACK_PPOCON_AUX_TYPE int
#define SCALAPACK_PPOCON_REAL_TYPE double
#define SCALAPACK_PPOCON_REAL_VALUE(value) value
#define SCALAPACK_PPOCON_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOCON_ASSERT_EQ(actual, expected, label) assert_pdpocon_eq((actual), (expected), (label))
#define SCALAPACK_PPOCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PPOCON_CALL(...) pdpocon_(__VA_ARGS__)

#include "scalapack_ppocon_test_template.h"

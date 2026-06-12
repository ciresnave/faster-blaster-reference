#include "../test_common.h"

extern void pdgecon_(const char *norm, int *n,
                     const double *a, int *ia, int *ja, int *desca,
                     double *anorm, double *rcond,
                     double *work, int *lwork, int *iwork, int *liwork, int *info);

static void assert_pdgecon_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PGECON_LABEL "pdgecon"
#define SCALAPACK_PGECON_TYPE double
#define SCALAPACK_PGECON_WORK_TYPE double
#define SCALAPACK_PGECON_AUX_TYPE int
#define SCALAPACK_PGECON_REAL_TYPE double
#define SCALAPACK_PGECON_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGECON_REAL_VALUE(value) value
#define SCALAPACK_PGECON_ASSERT_EQ(actual, expected, label) assert_pdgecon_eq((actual), (expected), (label))
#define SCALAPACK_PGECON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGECON_CALL(...) pdgecon_(__VA_ARGS__)

#include "scalapack_pgecon_test_template.h"

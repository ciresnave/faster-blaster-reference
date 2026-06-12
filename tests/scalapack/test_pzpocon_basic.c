#include "../test_common.h"

extern void pzpocon_(const char *uplo, int *n,
                     const double _Complex *a, int *ia, int *ja, int *desca,
                     double *anorm, double *rcond,
                     double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);

static void assert_pzpocon_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PPOCON_FN pzpocon_
#define SCALAPACK_PPOCON_LABEL "pzpocon"
#define SCALAPACK_PPOCON_TYPE double _Complex
#define SCALAPACK_PPOCON_WORK_TYPE double _Complex
#define SCALAPACK_PPOCON_AUX_TYPE double
#define SCALAPACK_PPOCON_REAL_TYPE double
#define SCALAPACK_PPOCON_REAL_VALUE(value) value
#define SCALAPACK_PPOCON_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PPOCON_ASSERT_EQ(actual, expected, label) assert_pzpocon_eq((actual), (expected), (label))
#define SCALAPACK_PPOCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PPOCON_CALL(...) pzpocon_(__VA_ARGS__)

#include "scalapack_ppocon_test_template.h"

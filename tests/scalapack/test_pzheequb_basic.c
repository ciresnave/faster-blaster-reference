#include "../test_common.h"

extern void pzheequb_(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                      double *s, double *scond, double *amax, double _Complex *work, int *info);

static void assert_pzheequb_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHEEQUB_FN pzheequb_
#define SCALAPACK_PHEEQUB_LABEL "pzheequb"
#define SCALAPACK_PHEEQUB_TYPE double _Complex
#define SCALAPACK_PHEEQUB_REAL_TYPE double
#define SCALAPACK_PHEEQUB_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEEQUB_REAL_VALUE(value) value
#define SCALAPACK_PHEEQUB_ASSERT_EQ(actual, expected, label) assert_pzheequb_eq((actual), (expected), (label))
#define SCALAPACK_PHEEQUB_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pheequb_complex_test_template.h"
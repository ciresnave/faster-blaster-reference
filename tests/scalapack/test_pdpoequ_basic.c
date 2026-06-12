#include "../test_common.h"

extern void pdpoequ_(int *n, const double *a, int *ia, int *ja, int *desca,
                     double *s, double *scond, double *amax, int *info);

static void assert_pdpoequ_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPOEQU_FN pdpoequ_
#define SCALAPACK_PPOEQU_LABEL "pdpoequ"
#define SCALAPACK_PPOEQU_TYPE double
#define SCALAPACK_PPOEQU_REAL_TYPE double
#define SCALAPACK_PPOEQU_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOEQU_REAL_VALUE(value) value
#define SCALAPACK_PPOEQU_ASSERT_EQ(actual, expected, label) assert_pdpoequ_eq((actual), (expected), (label))
#define SCALAPACK_PPOEQU_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_ppoequ_test_template.h"

#include "../test_common.h"

extern void pzpoequ_(int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                     double *s, double *scond, double *amax, int *info);

static void assert_pzpoequ_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PPOEQU_FN pzpoequ_
#define SCALAPACK_PPOEQU_LABEL "pzpoequ"
#define SCALAPACK_PPOEQU_TYPE double _Complex
#define SCALAPACK_PPOEQU_REAL_TYPE double
#define SCALAPACK_PPOEQU_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PPOEQU_REAL_VALUE(value) value
#define SCALAPACK_PPOEQU_ASSERT_EQ(actual, expected, label) assert_pzpoequ_eq((actual), (expected), (label))
#define SCALAPACK_PPOEQU_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_ppoequ_test_template.h"

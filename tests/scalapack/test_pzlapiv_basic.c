#include "../test_common.h"

extern void pzlapiv_(int *forwrd, int *m, int *n,
                     double _Complex *x, int *ix, int *jx, int *descx,
                     int *ipiv, int *descipiv);

static void assert_pzlapiv_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLAPIV_FN pzlapiv_
#define SCALAPACK_PLAPIV_LABEL "pzlapiv"
#define SCALAPACK_PLAPIV_VALUE_TYPE double _Complex
#define SCALAPACK_PLAPIV_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLAPIV_ASSERT_EQ(actual, expected, label) \
    assert_pzlapiv_eq((actual), (expected), (label))

#include "scalapack_plapiv_test_template.h"
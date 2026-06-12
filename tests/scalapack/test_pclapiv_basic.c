#include "../test_common.h"

extern void pclapiv_(int *forwrd, int *m, int *n,
                     float _Complex *x, int *ix, int *jx, int *descx,
                     int *ipiv, int *descipiv);

static void assert_pclapiv_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLAPIV_FN pclapiv_
#define SCALAPACK_PLAPIV_LABEL "pclapiv"
#define SCALAPACK_PLAPIV_VALUE_TYPE float _Complex
#define SCALAPACK_PLAPIV_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLAPIV_ASSERT_EQ(actual, expected, label) \
    assert_pclapiv_eq((actual), (expected), (label))

#include "scalapack_plapiv_test_template.h"
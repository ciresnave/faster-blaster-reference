#include "../test_common.h"

extern void clarfg_(int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *tau);
extern void pclarfg_(int *n, float _Complex *alpha, int *iax, int *jax,
                     float _Complex *x, int *ix, int *jx, int *descx,
                     int *incx, float _Complex *tau);

static void assert_pclarfg_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLARFG_FN pclarfg_
#define SCALAPACK_PLARFG_DIRECT_FN clarfg_
#define SCALAPACK_PLARFG_LABEL "pclarfg"
#define SCALAPACK_PLARFG_VALUE_TYPE float _Complex
#define SCALAPACK_PLARFG_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLARFG_ASSERT_EQ(actual, expected, label) \
    assert_pclarfg_eq((actual), (expected), (label))

#include "scalapack_plarfg_test_template.h"
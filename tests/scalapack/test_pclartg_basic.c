#include "../test_common.h"

extern void clartg_(float _Complex *f, float _Complex *g, float *cs,
                    float _Complex *sn, float _Complex *r);
extern void pclartg_(float _Complex *f, float _Complex *g, float *cs,
                     float _Complex *sn, float _Complex *r, int *ictxt);

static void assert_pclartg_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

static void assert_pclartg_complex_eq(float _Complex actual,
                                      float _Complex expected,
                                      const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PLARTG_FN pclartg_
#define SCALAPACK_PLARTG_DIRECT_FN clartg_
#define SCALAPACK_PLARTG_LABEL "pclartg"
#define SCALAPACK_PLARTG_REAL_TYPE float
#define SCALAPACK_PLARTG_COMPLEX_TYPE float _Complex
#define SCALAPACK_PLARTG_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLARTG_ASSERT_REAL_EQ(actual, expected, label) \
    assert_pclartg_real_eq((actual), (expected), (label))
#define SCALAPACK_PLARTG_ASSERT_COMPLEX_EQ(actual, expected, label) \
    assert_pclartg_complex_eq((actual), (expected), (label))
#define SCALAPACK_PLARTG_LARGE_F_REAL 3.0e30
#define SCALAPACK_PLARTG_LARGE_F_IMAG 4.0e30
#define SCALAPACK_PLARTG_LARGE_G_REAL -5.0e30
#define SCALAPACK_PLARTG_LARGE_G_IMAG 12.0e30

#include "scalapack_plartg_test_template.h"

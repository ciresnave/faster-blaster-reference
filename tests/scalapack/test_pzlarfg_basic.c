#include "../test_common.h"

extern void zlarfg_(int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *tau);
extern void pzlarfg_(int *n, double _Complex *alpha, int *iax, int *jax,
                     double _Complex *x, int *ix, int *jx, int *descx,
                     int *incx, double _Complex *tau);

static void assert_pzlarfg_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLARFG_FN pzlarfg_
#define SCALAPACK_PLARFG_DIRECT_FN zlarfg_
#define SCALAPACK_PLARFG_LABEL "pzlarfg"
#define SCALAPACK_PLARFG_VALUE_TYPE double _Complex
#define SCALAPACK_PLARFG_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLARFG_ASSERT_EQ(actual, expected, label) \
    assert_pzlarfg_eq((actual), (expected), (label))

#include "scalapack_plarfg_test_template.h"
#include "../test_common.h"

extern void zlartg_(double _Complex *f, double _Complex *g, double *cs,
                    double _Complex *sn, double _Complex *r);
extern void pzlartg_(double _Complex *f, double _Complex *g, double *cs,
                     double _Complex *sn, double _Complex *r, int *ictxt);

static void assert_pzlartg_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

static void assert_pzlartg_complex_eq(double _Complex actual,
                                      double _Complex expected,
                                      const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLARTG_FN pzlartg_
#define SCALAPACK_PLARTG_DIRECT_FN zlartg_
#define SCALAPACK_PLARTG_LABEL "pzlartg"
#define SCALAPACK_PLARTG_REAL_TYPE double
#define SCALAPACK_PLARTG_COMPLEX_TYPE double _Complex
#define SCALAPACK_PLARTG_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLARTG_ASSERT_REAL_EQ(actual, expected, label) \
    assert_pzlartg_real_eq((actual), (expected), (label))
#define SCALAPACK_PLARTG_ASSERT_COMPLEX_EQ(actual, expected, label) \
    assert_pzlartg_complex_eq((actual), (expected), (label))
#define SCALAPACK_PLARTG_LARGE_F_REAL 3.0e200
#define SCALAPACK_PLARTG_LARGE_F_IMAG 4.0e200
#define SCALAPACK_PLARTG_LARGE_G_REAL -5.0e200
#define SCALAPACK_PLARTG_LARGE_G_IMAG 12.0e200

#include "scalapack_plartg_test_template.h"

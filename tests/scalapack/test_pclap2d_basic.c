#include "../test_common.h"

extern void pclap2d_(int *m, int *n,
                     const float _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb,
                     int *info);
extern void pclap2d(int *m, int *n,
                    const float _Complex *a, int *ia, int *ja, int *desca,
                    double _Complex *b, int *ib, int *jb, int *descb,
                    int *info);

static void assert_pclap2d_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLAP2D_FN pclap2d_
#define SCALAPACK_PLAP2D_ALIAS_FN pclap2d
#define SCALAPACK_PLAP2D_LABEL "pclap2d"
#define SCALAPACK_PLAP2D_INPUT_TYPE float _Complex
#define SCALAPACK_PLAP2D_OUTPUT_TYPE double _Complex
#define SCALAPACK_PLAP2D_INPUT_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLAP2D_OUTPUT_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLAP2D_ASSERT_EQ(actual, expected, label) \
    assert_pclap2d_eq((actual), (expected), (label))

#include "scalapack_plap2d_test_template.h"
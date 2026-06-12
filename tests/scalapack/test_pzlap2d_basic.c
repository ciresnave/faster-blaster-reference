#include "../test_common.h"

extern void pzlap2d_(int *m, int *n,
                     const double _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb,
                     int *info);
extern void pzlap2d(int *m, int *n,
                    const double _Complex *a, int *ia, int *ja, int *desca,
                    float _Complex *b, int *ib, int *jb, int *descb,
                    int *info);

static void assert_pzlap2d_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLAP2D_FN pzlap2d_
#define SCALAPACK_PLAP2D_ALIAS_FN pzlap2d
#define SCALAPACK_PLAP2D_LABEL "pzlap2d"
#define SCALAPACK_PLAP2D_INPUT_TYPE double _Complex
#define SCALAPACK_PLAP2D_OUTPUT_TYPE float _Complex
#define SCALAPACK_PLAP2D_INPUT_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLAP2D_OUTPUT_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLAP2D_ASSERT_EQ(actual, expected, label) \
    assert_pzlap2d_eq((actual), (expected), (label))

#include "scalapack_plap2d_test_template.h"
#include "../test_common.h"

extern void pclap2e_(int *m, int *n,
                     const float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb,
                     int *info);
extern void pclap2e(int *m, int *n,
                    const float _Complex *a, int *ia, int *ja, int *desca,
                    float _Complex *b, int *ib, int *jb, int *descb,
                    int *info);

static void assert_pclap2e_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLAP2E_FN pclap2e_
#define SCALAPACK_PLAP2E_ALIAS_FN pclap2e
#define SCALAPACK_PLAP2E_LABEL "pclap2e"
#define SCALAPACK_PLAP2E_VALUE_TYPE float _Complex
#define SCALAPACK_PLAP2E_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLAP2E_ASSERT_EQ(actual, expected, label) \
    assert_pclap2e_eq((actual), (expected), (label))

#include "scalapack_plap2e_test_template.h"
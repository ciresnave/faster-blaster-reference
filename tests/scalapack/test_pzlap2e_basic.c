#include "../test_common.h"

extern void pzlap2e_(int *m, int *n,
                     const double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb,
                     int *info);
extern void pzlap2e(int *m, int *n,
                    const double _Complex *a, int *ia, int *ja, int *desca,
                    double _Complex *b, int *ib, int *jb, int *descb,
                    int *info);

static void assert_pzlap2e_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLAP2E_FN pzlap2e_
#define SCALAPACK_PLAP2E_ALIAS_FN pzlap2e
#define SCALAPACK_PLAP2E_LABEL "pzlap2e"
#define SCALAPACK_PLAP2E_VALUE_TYPE double _Complex
#define SCALAPACK_PLAP2E_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLAP2E_ASSERT_EQ(actual, expected, label) \
    assert_pzlap2e_eq((actual), (expected), (label))

#include "scalapack_plap2e_test_template.h"
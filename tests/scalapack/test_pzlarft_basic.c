#include "../test_common.h"

extern void zlarft_(const char *direct, const char *storev, const int *n, const int *k,
                    const double _Complex *v, const int *ldv,
                    const double _Complex *tau, double _Complex *t, const int *ldt);
extern void pzlarft_(const char *direct, const char *storev, int *n, int *k,
                     const double _Complex *v, int *iv, int *jv, int *descv,
                     const double _Complex *tau, double _Complex *t, int *it, int *jt, int *desct);

static void assert_pzlarft_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLARFT_FN pzlarft_
#define SCALAPACK_PLARFT_DIRECT_FN zlarft_
#define SCALAPACK_PLARFT_LABEL "pzlarft"
#define SCALAPACK_PLARFT_VALUE_TYPE double _Complex
#define SCALAPACK_PLARFT_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLARFT_ASSERT_EQ(actual, expected, label) \
    assert_pzlarft_eq((actual), (expected), (label))

#include "scalapack_plarft_test_template.h"
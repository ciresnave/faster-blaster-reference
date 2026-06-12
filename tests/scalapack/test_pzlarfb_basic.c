#include "../test_common.h"

extern void zlarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                    const int *m, const int *n, const int *k,
                    const double _Complex *v, const int *ldv,
                    const double _Complex *t, const int *ldt,
                    double _Complex *c, const int *ldc,
                    double _Complex *work, const int *ldwork);
extern void pzlarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                     int *m, int *n, int *k,
                     const double _Complex *v, int *iv, int *jv, int *descv,
                     const double _Complex *t, int *it, int *jt, int *desct,
                     double _Complex *c, int *ic, int *jc, int *descc,
                     double _Complex *work, int *ldwork);

static void assert_pzlarfb_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLARFB_FN pzlarfb_
#define SCALAPACK_PLARFB_DIRECT_FN zlarfb_
#define SCALAPACK_PLARFB_LABEL "pzlarfb"
#define SCALAPACK_PLARFB_VALUE_TYPE double _Complex
#define SCALAPACK_PLARFB_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLARFB_ASSERT_EQ(actual, expected, label) \
    assert_pzlarfb_eq((actual), (expected), (label))

#include "scalapack_plarfb_test_template.h"
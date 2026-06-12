#include "../test_common.h"

extern void zlarf_(char *side, char *trans, int *m, int *n,
                   double _Complex *v, int *incv, double _Complex *tau,
                   double _Complex *c, int *ldc);
extern void pzlarf_(const char *side, int *m, int *n,
                    const double _Complex *v, int *iv, int *jv, int *descv,
                    int *incv, const double _Complex *tau,
                    double _Complex *c, int *ic, int *jc, int *descc,
                    double _Complex *work);

static void assert_pzlarf_eq(double _Complex actual,
                             double _Complex expected,
                             const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLARF_FN pzlarf_
#define SCALAPACK_PLARF_DIRECT_FN zlarf_
#define SCALAPACK_PLARF_LABEL "pzlarf"
#define SCALAPACK_PLARF_VALUE_TYPE double _Complex
#define SCALAPACK_PLARF_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLARF_ASSERT_EQ(actual, expected, label) \
    assert_pzlarf_eq((actual), (expected), (label))

#include "scalapack_plarf_test_template.h"
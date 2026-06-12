#include "../test_common.h"

extern void clarf_(char *side, char *trans, int *m, int *n,
                   float _Complex *v, int *incv, float _Complex *tau,
                   float _Complex *c, int *ldc);
extern void pclarf_(const char *side, int *m, int *n,
                    const float _Complex *v, int *iv, int *jv, int *descv,
                    int *incv, const float _Complex *tau,
                    float _Complex *c, int *ic, int *jc, int *descc,
                    float _Complex *work);

static void assert_pclarf_eq(float _Complex actual,
                             float _Complex expected,
                             const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLARF_FN pclarf_
#define SCALAPACK_PLARF_DIRECT_FN clarf_
#define SCALAPACK_PLARF_LABEL "pclarf"
#define SCALAPACK_PLARF_VALUE_TYPE float _Complex
#define SCALAPACK_PLARF_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLARF_ASSERT_EQ(actual, expected, label) \
    assert_pclarf_eq((actual), (expected), (label))

#include "scalapack_plarf_test_template.h"
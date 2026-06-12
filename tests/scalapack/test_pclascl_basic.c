#include "../test_common.h"

extern void clascl_(char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n,
                    float _Complex *a, int *lda, int *info);
extern void pclascl_(const char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n,
                     float _Complex *a, int *ia, int *ja, int *desca, int *info);

static void assert_pclascl_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLASCL_FN pclascl_
#define SCALAPACK_PLASCL_DIRECT_FN clascl_
#define SCALAPACK_PLASCL_LABEL "pclascl"
#define SCALAPACK_PLASCL_REAL_TYPE float
#define SCALAPACK_PLASCL_VALUE_TYPE float _Complex
#define SCALAPACK_PLASCL_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLASCL_ASSERT_EQ(actual, expected, label) \
    assert_pclascl_eq((actual), (expected), (label))

#include "scalapack_plascl_test_template.h"

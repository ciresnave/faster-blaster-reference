#include "../test_common.h"

extern void pclaset_(const char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta,
                     float _Complex *a, int *ia, int *ja, int *desca);
extern void pclaset(const char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta,
                    float _Complex *a, int *ia, int *ja, int *desca);

static void assert_pclaset_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLASET_FN pclaset_
#define SCALAPACK_PLASET_ALIAS_FN pclaset
#define SCALAPACK_PLASET_LABEL "pclaset"
#define SCALAPACK_PLASET_VALUE_TYPE float _Complex
#define SCALAPACK_PLASET_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLASET_ASSERT_EQ(actual, expected, label) assert_pclaset_eq((actual), (expected), (label))

#include "scalapack_plaset_alias_test_template.h"
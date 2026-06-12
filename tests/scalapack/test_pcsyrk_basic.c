#include "../test_common.h"

extern void pcsyrk(const char *uplo, const char *trans, int *n, int *k, float _Complex *alpha,
                   const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *beta, float _Complex *c,
                   int *ic, int *jc, int *descc);

static void assert_pcsyrk_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PSYRK_FN pcsyrk
#define SCALAPACK_PSYRK_LABEL "pcsyrk"
#define SCALAPACK_PSYRK_TYPE float _Complex
#define SCALAPACK_PSYRK_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYRK_ASSERT_EQ(actual, expected, label) assert_pcsyrk_eq((actual), (expected), (label))

#include "scalapack_psyrk_test_template.h"

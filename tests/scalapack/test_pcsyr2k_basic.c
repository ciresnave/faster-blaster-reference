#include "../test_common.h"

extern void pcsyr2k(const char *uplo, const char *trans, int *n, int *k, float _Complex *alpha,
                    const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib,
                    int *jb, int *descb, float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);

static void assert_pcsyr2k_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PSYR2K_FN pcsyr2k
#define SCALAPACK_PSYR2K_LABEL "pcsyr2k"
#define SCALAPACK_PSYR2K_TYPE float _Complex
#define SCALAPACK_PSYR2K_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYR2K_ASSERT_EQ(actual, expected, label) assert_pcsyr2k_eq((actual), (expected), (label))

#include "scalapack_psyr2k_test_template.h"

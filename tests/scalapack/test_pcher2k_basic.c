#include "../test_common.h"

extern void pcher2k_(const char *uplo, const char *trans, int *n, int *k, float _Complex *alpha,
                     const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb,
                     int *descb, float *beta, float _Complex *c, int *ic, int *jc, int *descc);

static void assert_pcher2k_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PHER2K_FN pcher2k_
#define SCALAPACK_PHER2K_LABEL "pcher2k"
#define SCALAPACK_PHER2K_TYPE float _Complex
#define SCALAPACK_PHER2K_REAL_TYPE float
#define SCALAPACK_PHER2K_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHER2K_REAL(value) crealf(value)
#define SCALAPACK_PHER2K_IMAG(value) cimagf(value)
#define SCALAPACK_PHER2K_CONJ(value) conjf(value)
#define SCALAPACK_PHER2K_ASSERT_EQ(actual, expected, label) assert_pcher2k_eq((actual), (expected), (label))

#include "scalapack_pher2k_test_template.h"

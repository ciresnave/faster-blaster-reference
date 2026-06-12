#include "../test_common.h"

extern void pchemm_(const char *side, const char *uplo, int *m, int *n, float _Complex *alpha, const float _Complex *a,
                    int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb, int *descb,
                    float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);

static void assert_pchemm_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PHEMM_FN pchemm_
#define SCALAPACK_PHEMM_LABEL "pchemm"
#define SCALAPACK_PHEMM_TYPE float _Complex
#define SCALAPACK_PHEMM_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEMM_REAL(value) crealf(value)
#define SCALAPACK_PHEMM_CONJ(value) conjf(value)
#define SCALAPACK_PHEMM_ASSERT_EQ(actual, expected, label) assert_pchemm_eq((actual), (expected), (label))

#include "scalapack_phemm_test_template.h"

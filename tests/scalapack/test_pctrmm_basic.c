#include "../test_common.h"

extern void pctrmm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b,
                    int *ib, int *jb, int *descb);

static void assert_pctrmm_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PTRMM_FN pctrmm_
#define SCALAPACK_PTRMM_LABEL "pctrmm"
#define SCALAPACK_PTRMM_TYPE float _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PTRMM_ASSERT_EQ(actual, expected, label) assert_pctrmm_eq((actual), (expected), (label))

#include "scalapack_ptrmm_test_template.h"

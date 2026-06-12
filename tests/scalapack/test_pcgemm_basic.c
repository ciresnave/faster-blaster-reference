#include "../test_common.h"

extern void pcgemm_(const char *transa, const char *transb, int *m, int *n, int *k, float _Complex *alpha,
                    const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib,
                    int *jb, int *descb, float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);

static void assert_pcgemm_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PGEMM_FN pcgemm_
#define SCALAPACK_PGEMM_LABEL "pcgemm"
#define SCALAPACK_PGEMM_TYPE float _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PGEMM_ASSERT_EQ(actual, expected, label) assert_pcgemm_eq((actual), (expected), (label))

#include "scalapack_pgemm_test_template.h"

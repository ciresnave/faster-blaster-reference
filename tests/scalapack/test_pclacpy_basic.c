#include "../test_common.h"

extern void clacpy_(char *uplo, int *m, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);
extern void pclacpy_(const char *uplo, int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb);

static void assert_pclacpy_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PLACPY_FN pclacpy_
#define SCALAPACK_PLACPY_DIRECT_FN clacpy_
#define SCALAPACK_PLACPY_LABEL "pclacpy"
#define SCALAPACK_PLACPY_TYPE float _Complex
#define SCALAPACK_PLACPY_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PLACPY_ASSERT_EQ(actual, expected, label) assert_pclacpy_eq((actual), (expected), (label))

#include "scalapack_placpy_test_template.h"

/* End of test_pclacpy_basic.c */
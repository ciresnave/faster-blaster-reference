#include "../test_common.h"

extern void chegst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    int *info);
extern void pchegst_(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);

static void assert_pchegst_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pchegst_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PHEGST_FN pchegst_
#define SCALAPACK_PHEGST_DIRECT_FN chegst_
#define SCALAPACK_PHEGST_LABEL "pchegst"
#define SCALAPACK_PHEGST_TYPE float _Complex
#define SCALAPACK_PHEGST_REAL_TYPE float
#define SCALAPACK_PHEGST_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEGST_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pchegst_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEGST_ASSERT_REAL_EQ(actual, expected, label) assert_pchegst_real_eq((actual), (expected), (label))

#include "scalapack_phegst_test_template.h"

/* End of test_pchegst_basic.c */
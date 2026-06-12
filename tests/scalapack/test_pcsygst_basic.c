#include "../test_common.h"

extern void csygst_(int *itype, const char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b,
                    int *ldb, int *info);
extern void pcsygst_(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);

static void assert_pcsygst_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(__real__ actual, __real__ expected, 1.0e-5F, label);
    ASSERT_EQ_FLT(__imag__ actual, __imag__ expected, 1.0e-5F, label);
}

static void assert_pcsygst_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PSYGST_FN pcsygst_
#define SCALAPACK_PSYGST_DIRECT_FN csygst_
#define SCALAPACK_PSYGST_LABEL "pcsygst"
#define SCALAPACK_PSYGST_TYPE float _Complex
#define SCALAPACK_PSYGST_REAL_TYPE float
#define SCALAPACK_PSYGST_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYGST_ASSERT_EQ(actual, expected, label) assert_pcsygst_complex_eq((actual), (expected), (label))
#define SCALAPACK_PSYGST_ASSERT_REAL_EQ(actual, expected, label) assert_pcsygst_real_eq((actual), (expected), (label))

#include "scalapack_psygst_test_template.h"
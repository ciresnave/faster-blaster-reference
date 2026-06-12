#include "../test_common.h"

extern void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pcsytrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d,
                     float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pcsytrd_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(__real__ actual, __real__ expected, 1.0e-5F, label);
    ASSERT_EQ_FLT(__imag__ actual, __imag__ expected, 1.0e-5F, label);
}

static void assert_pcsytrd_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PSYTRD_COMPLEX_FN pcsytrd_
#define SCALAPACK_PSYTRD_COMPLEX_DIRECT_FN chetrd_
#define SCALAPACK_PSYTRD_COMPLEX_LABEL "pcsytrd"
#define SCALAPACK_PSYTRD_COMPLEX_TYPE float _Complex
#define SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE float
#define SCALAPACK_PSYTRD_COMPLEX_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYTRD_COMPLEX_ASSERT_EQ(actual, expected, label) assert_pcsytrd_eq((actual), (expected), (label))
#define SCALAPACK_PSYTRD_COMPLEX_ASSERT_REAL_EQ(actual, expected, label) assert_pcsytrd_real_eq((actual), (expected), (label))

#include "scalapack_psytrd_complex_test_template.h"
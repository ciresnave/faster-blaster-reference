#include "../test_common.h"

extern void chetrd_(char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);
extern void pchetrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e,
                     float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pchetrd_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pchetrd_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PHETRD_FN pchetrd_
#define SCALAPACK_PHETRD_DIRECT_FN chetrd_
#define SCALAPACK_PHETRD_LABEL "pchetrd"
#define SCALAPACK_PHETRD_TYPE float _Complex
#define SCALAPACK_PHETRD_REAL_TYPE float
#define SCALAPACK_PHETRD_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHETRD_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pchetrd_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHETRD_ASSERT_REAL_EQ(actual, expected, label) assert_pchetrd_real_eq((actual), (expected), (label))

#include "scalapack_phetrd_test_template.h"

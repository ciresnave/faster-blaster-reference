#include "../test_common.h"

extern void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);
extern void pcgehrd_(int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *tau, float _Complex *work, int *lwork, int *info);

static void assert_pcgehrd_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PGEHRD_FN pcgehrd_
#define SCALAPACK_PGEHRD_DIRECT_FN cgehrd_
#define SCALAPACK_PGEHRD_LABEL "pcgehrd"
#define SCALAPACK_PGEHRD_TYPE float _Complex
#define SCALAPACK_PGEHRD_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PGEHRD_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pcgehrd_complex_eq((actual), (expected), (label))

#include "scalapack_pgehrd_test_template.h"

/* End of test_pcgehrd_basic.c */
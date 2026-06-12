#include "../test_common.h"

extern void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
                    float _Complex *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, int *info);
extern void pchseqr_(const char *job, const char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ih,
                     int *jh, int *desch, float _Complex *w, float _Complex *z, int *iz, int *jz, int *descz,
                     float _Complex *work, int *lwork, int *info);

static void assert_pchseqr_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PHSEQR_FN pchseqr_
#define SCALAPACK_PHSEQR_DIRECT_FN chseqr_
#define SCALAPACK_PHSEQR_LABEL "pchseqr"
#define SCALAPACK_PHSEQR_TYPE float _Complex
#define SCALAPACK_PHSEQR_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHSEQR_ASSERT_EQ(actual, expected, label) assert_pchseqr_eq((actual), (expected), (label))

#include "scalapack_phseqr_test_template.h"

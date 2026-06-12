#include "../test_common.h"

extern void cgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                    float _Complex *a, int *lda, float _Complex *w, float _Complex *vl, int *ldvl,
                    float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm,
                    float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
extern void pcgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     float _Complex *a, int *ia, int *ja, int *desca, float _Complex *w, float _Complex *vl,
                     int *ldvl, float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm,
                     float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);

static void assert_pcgeevx_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pcgeevx_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PGEEVX_FN pcgeevx_
#define SCALAPACK_PGEEVX_DIRECT_FN cgeevx_
#define SCALAPACK_PGEEVX_LABEL "pcgeevx"
#define SCALAPACK_PGEEVX_TYPE float _Complex
#define SCALAPACK_PGEEVX_REAL_TYPE float
#define SCALAPACK_PGEEVX_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PGEEVX_ASSERT_EQ(actual, expected, label) assert_pcgeevx_eq((actual), (expected), (label))
#define SCALAPACK_PGEEVX_ASSERT_REAL_EQ(actual, expected, label) assert_pcgeevx_real_eq((actual), (expected), (label))

#include "scalapack_pgeevx_test_template.h"

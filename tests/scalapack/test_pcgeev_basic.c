#include "../test_common.h"

extern void cgeev_(const char *jobvl, const char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w,
                   float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork,
                   float *rwork, int *info);
extern void pcgeev_(const char *jobvl, const char *jobvr, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                    float _Complex *w, float _Complex *vl, int *ivl, int *jvl, int *descvl, float _Complex *vr,
                    int *ivr, int *jvr, int *descvr, float _Complex *work, int *lwork, float *rwork, int *info);

static void assert_pcgeev_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PGEEV_FN pcgeev_
#define SCALAPACK_PGEEV_DIRECT_FN cgeev_
#define SCALAPACK_PGEEV_LABEL "pcgeev"
#define SCALAPACK_PGEEV_TYPE float _Complex
#define SCALAPACK_PGEEV_REAL_TYPE float
#define SCALAPACK_PGEEV_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PGEEV_ASSERT_EQ(actual, expected, label) assert_pcgeev_eq((actual), (expected), (label))

#include "scalapack_pgeev_test_template.h"
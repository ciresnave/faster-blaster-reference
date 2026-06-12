#include "../test_common.h"

extern void cheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork,
                    int *info);
extern void pcheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork,
                     float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static void assert_pcheevd_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pcheevd_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PHEEVD_FN pcheevd_
#define SCALAPACK_PHEEVD_DIRECT_FN cheevd_
#define SCALAPACK_PHEEVD_LABEL "pcheevd"
#define SCALAPACK_PHEEVD_TYPE float _Complex
#define SCALAPACK_PHEEVD_REAL_TYPE float
#define SCALAPACK_PHEEVD_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEEVD_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pcheevd_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEEVD_ASSERT_REAL_EQ(actual, expected, label) assert_pcheevd_real_eq((actual), (expected), (label))

#include "scalapack_pheevd_test_template.h"

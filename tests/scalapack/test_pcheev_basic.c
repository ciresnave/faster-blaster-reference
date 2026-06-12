#include "../test_common.h"

extern void cheev_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                   float _Complex *work, int *lwork, float *rwork, int *info);
extern void pcheev_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                    float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork,
                    float *rwork, int *lrwork, int *info);

static void assert_pcheev_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pcheev_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PHEEV_FN pcheev_
#define SCALAPACK_PHEEV_DIRECT_FN cheev_
#define SCALAPACK_PHEEV_LABEL "pcheev"
#define SCALAPACK_PHEEV_TYPE float _Complex
#define SCALAPACK_PHEEV_REAL_TYPE float
#define SCALAPACK_PHEEV_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEEV_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pcheev_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEEV_ASSERT_REAL_EQ(actual, expected, label) assert_pcheev_real_eq((actual), (expected), (label))

#include "scalapack_pheev_test_template.h"

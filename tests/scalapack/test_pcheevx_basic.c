#include "../test_common.h"

extern void cheevx_(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda, float *vl,
                    float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz,
                    float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail, int *info);
extern void pcheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *ia,
                     int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz,
                     float *w, float *orfac, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work,
                     int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr,
                     float *gap, int *info);

static void assert_pcheevx_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pcheevx_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PHEEVX_FN pcheevx_
#define SCALAPACK_PHEEVX_DIRECT_FN cheevx_
#define SCALAPACK_PHEEVX_LABEL "pcheevx"
#define SCALAPACK_PHEEVX_TYPE float _Complex
#define SCALAPACK_PHEEVX_REAL_TYPE float
#define SCALAPACK_PHEEVX_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEEVX_ASSERT_COMPLEX_EQ(actual, expected, label) \
    assert_pcheevx_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEEVX_ASSERT_REAL_EQ(actual, expected, label) assert_pcheevx_real_eq((actual), (expected), (label))

#include "scalapack_pheevx_test_template.h"

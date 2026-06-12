#include "../test_common.h"

extern void chegvd_(int *itype, char *jobz, char *uplo, int *n, float _Complex *a, int *lda, float _Complex *b,
                    int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void pchegvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                     int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *z,
                     int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                     int *iwork, int *liwork, int *info);

static void assert_pchegvd_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pchegvd_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PHEGVD_FN pchegvd_
#define SCALAPACK_PHEGVD_DIRECT_FN chegvd_
#define SCALAPACK_PHEGVD_LABEL "pchegvd"
#define SCALAPACK_PHEGVD_TYPE float _Complex
#define SCALAPACK_PHEGVD_REAL_TYPE float
#define SCALAPACK_PHEGVD_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEGVD_ASSERT_COMPLEX_EQ(actual, expected, label) \
    assert_pchegvd_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEGVD_ASSERT_REAL_EQ(actual, expected, label) assert_pchegvd_real_eq((actual), (expected), (label))

#include "scalapack_phegvd_test_template.h"
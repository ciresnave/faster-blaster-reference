#include "../test_common.h"

extern void chegvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
                    int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork,
                    float *rwork, int *iwork, int *ifail, int *info);
extern void pchegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                     int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *vl,
                     float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *iz,
                     int *jz, int *descz, float *orfac, float _Complex *work, int *lwork, float *rwork,
                     int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);

static void assert_pchegvx_complex_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

static void assert_pchegvx_real_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PHEGVX_FN pchegvx_
#define SCALAPACK_PHEGVX_DIRECT_FN chegvx_
#define SCALAPACK_PHEGVX_LABEL "pchegvx"
#define SCALAPACK_PHEGVX_TYPE float _Complex
#define SCALAPACK_PHEGVX_REAL_TYPE float
#define SCALAPACK_PHEGVX_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEGVX_ASSERT_COMPLEX_EQ(actual, expected, label) \
    assert_pchegvx_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEGVX_ASSERT_REAL_EQ(actual, expected, label) assert_pchegvx_real_eq((actual), (expected), (label))

#include "scalapack_phegvx_test_template.h"

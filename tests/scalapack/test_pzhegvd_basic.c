#include "../test_common.h"

extern void zhegvd_(int *itype, char *jobz, char *uplo, int *n, double _Complex *a, int *lda, double _Complex *b,
                    int *ldb, double *w, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void pzhegvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia,
                     int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w,
                     double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork,
                     double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static void assert_pzhegvd_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzhegvd_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PHEGVD_FN pzhegvd_
#define SCALAPACK_PHEGVD_DIRECT_FN zhegvd_
#define SCALAPACK_PHEGVD_LABEL "pzhegvd"
#define SCALAPACK_PHEGVD_TYPE double _Complex
#define SCALAPACK_PHEGVD_REAL_TYPE double
#define SCALAPACK_PHEGVD_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEGVD_ASSERT_COMPLEX_EQ(actual, expected, label) \
    assert_pzhegvd_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEGVD_ASSERT_REAL_EQ(actual, expected, label) assert_pzhegvd_real_eq((actual), (expected), (label))

#include "scalapack_phegvd_test_template.h"
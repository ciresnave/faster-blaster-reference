#include "../test_common.h"

extern void zhegvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol,
                    int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork,
                    double *rwork, int *iwork, int *ifail, int *info);
extern void pzhegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n,
                     double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb,
                     int *descb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
                     double _Complex *z, int *iz, int *jz, int *descz, double *orfac, double _Complex *work,
                     int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr,
                     double *gap, int *info);

static void assert_pzhegvx_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzhegvx_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PHEGVX_FN pzhegvx_
#define SCALAPACK_PHEGVX_DIRECT_FN zhegvx_
#define SCALAPACK_PHEGVX_LABEL "pzhegvx"
#define SCALAPACK_PHEGVX_TYPE double _Complex
#define SCALAPACK_PHEGVX_REAL_TYPE double
#define SCALAPACK_PHEGVX_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEGVX_ASSERT_COMPLEX_EQ(actual, expected, label) \
    assert_pzhegvx_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEGVX_ASSERT_REAL_EQ(actual, expected, label) assert_pzhegvx_real_eq((actual), (expected), (label))

#include "scalapack_phegvx_test_template.h"

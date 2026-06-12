#include "../test_common.h"

extern void zheevx_(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda, double *vl,
                    double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
                    int *ldz, double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail,
                    int *info);
extern void pzheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *ia,
                     int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                     int *nz, double *w, double *orfac, double _Complex *z, int *iz, int *jz, int *descz,
                     double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork,
                     int *ifail, int *iclustr, double *gap, int *info);

static void assert_pzheevx_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzheevx_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PHEEVX_FN pzheevx_
#define SCALAPACK_PHEEVX_DIRECT_FN zheevx_
#define SCALAPACK_PHEEVX_LABEL "pzheevx"
#define SCALAPACK_PHEEVX_TYPE double _Complex
#define SCALAPACK_PHEEVX_REAL_TYPE double
#define SCALAPACK_PHEEVX_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEEVX_ASSERT_COMPLEX_EQ(actual, expected, label) \
    assert_pzheevx_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEEVX_ASSERT_REAL_EQ(actual, expected, label) assert_pzheevx_real_eq((actual), (expected), (label))

#include "scalapack_pheevx_test_template.h"

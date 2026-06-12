#include "../test_common.h"

extern void zheev_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                   double _Complex *work, int *lwork, double *rwork, int *info);
extern void pzheev_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                    double *w, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork,
                    double *rwork, int *lrwork, int *info);

static void assert_pzheev_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzheev_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PHEEV_FN pzheev_
#define SCALAPACK_PHEEV_DIRECT_FN zheev_
#define SCALAPACK_PHEEV_LABEL "pzheev"
#define SCALAPACK_PHEEV_TYPE double _Complex
#define SCALAPACK_PHEEV_REAL_TYPE double
#define SCALAPACK_PHEEV_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEEV_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pzheev_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEEV_ASSERT_REAL_EQ(actual, expected, label) assert_pzheev_real_eq((actual), (expected), (label))

#include "scalapack_pheev_test_template.h"

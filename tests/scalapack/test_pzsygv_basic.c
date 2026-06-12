#include "../test_common.h"

extern void zsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                   int *info);
extern void pzsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja,
                    int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w,
                    double _Complex *work, int *lwork, double *rwork, int *info);

static void assert_pzsygv_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(__real__ actual, __real__ expected, 1.0e-12, label);
    ASSERT_EQ_DBL(__imag__ actual, __imag__ expected, 1.0e-12, label);
}

static void assert_pzsygv_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PSYGV_COMPLEX_FN pzsygv_
#define SCALAPACK_PSYGV_COMPLEX_DIRECT_FN zsygv_
#define SCALAPACK_PSYGV_COMPLEX_LABEL "pzsygv"
#define SCALAPACK_PSYGV_COMPLEX_TYPE double _Complex
#define SCALAPACK_PSYGV_COMPLEX_REAL_TYPE double
#define SCALAPACK_PSYGV_COMPLEX_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYGV_COMPLEX_ASSERT_EQ(actual, expected, label) assert_pzsygv_complex_eq((actual), (expected), (label))
#define SCALAPACK_PSYGV_COMPLEX_ASSERT_REAL_EQ(actual, expected, label) assert_pzsygv_real_eq((actual), (expected), (label))

#include "scalapack_psygv_complex_test_template.h"
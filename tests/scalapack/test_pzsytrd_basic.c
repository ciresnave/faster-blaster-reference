#include "../test_common.h"

extern void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void pzsytrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d,
                     double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void assert_pzsytrd_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(__real__ actual, __real__ expected, 1.0e-12, label);
    ASSERT_EQ_DBL(__imag__ actual, __imag__ expected, 1.0e-12, label);
}

static void assert_pzsytrd_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PSYTRD_COMPLEX_FN pzsytrd_
#define SCALAPACK_PSYTRD_COMPLEX_DIRECT_FN zhetrd_
#define SCALAPACK_PSYTRD_COMPLEX_LABEL "pzsytrd"
#define SCALAPACK_PSYTRD_COMPLEX_TYPE double _Complex
#define SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE double
#define SCALAPACK_PSYTRD_COMPLEX_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYTRD_COMPLEX_ASSERT_EQ(actual, expected, label) assert_pzsytrd_eq((actual), (expected), (label))
#define SCALAPACK_PSYTRD_COMPLEX_ASSERT_REAL_EQ(actual, expected, label) assert_pzsytrd_real_eq((actual), (expected), (label))

#include "scalapack_psytrd_complex_test_template.h"
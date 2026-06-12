#include "../test_common.h"

extern void zhetrd_(char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);
extern void pzhetrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d,
                     double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void assert_pzhetrd_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzhetrd_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PHETRD_FN pzhetrd_
#define SCALAPACK_PHETRD_DIRECT_FN zhetrd_
#define SCALAPACK_PHETRD_LABEL "pzhetrd"
#define SCALAPACK_PHETRD_TYPE double _Complex
#define SCALAPACK_PHETRD_REAL_TYPE double
#define SCALAPACK_PHETRD_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHETRD_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pzhetrd_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHETRD_ASSERT_REAL_EQ(actual, expected, label) assert_pzhetrd_real_eq((actual), (expected), (label))

#include "scalapack_phetrd_test_template.h"

#include "../test_common.h"

extern void zsygst_(int *itype, const char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b,
                    int *ldb, int *info);
extern void pzsygst_(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);

static void assert_pzsygst_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(__real__ actual, __real__ expected, 1.0e-12, label);
    ASSERT_EQ_DBL(__imag__ actual, __imag__ expected, 1.0e-12, label);
}

static void assert_pzsygst_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PSYGST_FN pzsygst_
#define SCALAPACK_PSYGST_DIRECT_FN zsygst_
#define SCALAPACK_PSYGST_LABEL "pzsygst"
#define SCALAPACK_PSYGST_TYPE double _Complex
#define SCALAPACK_PSYGST_REAL_TYPE double
#define SCALAPACK_PSYGST_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYGST_ASSERT_EQ(actual, expected, label) assert_pzsygst_complex_eq((actual), (expected), (label))
#define SCALAPACK_PSYGST_ASSERT_REAL_EQ(actual, expected, label) assert_pzsygst_real_eq((actual), (expected), (label))

#include "scalapack_psygst_test_template.h"
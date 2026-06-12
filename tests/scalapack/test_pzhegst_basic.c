#include "../test_common.h"

extern void zhegst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b,
                    int *ldb, int *info);
extern void pzhegst_(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);

static void assert_pzhegst_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzhegst_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PHEGST_FN pzhegst_
#define SCALAPACK_PHEGST_DIRECT_FN zhegst_
#define SCALAPACK_PHEGST_LABEL "pzhegst"
#define SCALAPACK_PHEGST_TYPE double _Complex
#define SCALAPACK_PHEGST_REAL_TYPE double
#define SCALAPACK_PHEGST_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEGST_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pzhegst_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEGST_ASSERT_REAL_EQ(actual, expected, label) assert_pzhegst_real_eq((actual), (expected), (label))

#include "scalapack_phegst_test_template.h"

#include "../test_common.h"

extern void zlacpy_(char *uplo, int *m, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb);
extern void pzlacpy_(const char *uplo, int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb);

static void assert_pzlacpy_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLACPY_FN pzlacpy_
#define SCALAPACK_PLACPY_DIRECT_FN zlacpy_
#define SCALAPACK_PLACPY_LABEL "pzlacpy"
#define SCALAPACK_PLACPY_TYPE double _Complex
#define SCALAPACK_PLACPY_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PLACPY_ASSERT_EQ(actual, expected, label) assert_pzlacpy_eq((actual), (expected), (label))

#include "scalapack_placpy_test_template.h"

/* End of test_pzlacpy_basic.c */
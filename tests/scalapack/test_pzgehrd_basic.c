#include "../test_common.h"

extern void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda, double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);
extern void pzgehrd_(int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void assert_pzgehrd_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGEHRD_FN pzgehrd_
#define SCALAPACK_PGEHRD_DIRECT_FN zgehrd_
#define SCALAPACK_PGEHRD_LABEL "pzgehrd"
#define SCALAPACK_PGEHRD_TYPE double _Complex
#define SCALAPACK_PGEHRD_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PGEHRD_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pzgehrd_complex_eq((actual), (expected), (label))

#include "scalapack_pgehrd_test_template.h"

/* End of test_pzgehrd_basic.c */
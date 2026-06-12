#include "../test_common.h"

extern void pzpotrs_(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pzpotrs_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PPOTRS_FN pzpotrs_
#define SCALAPACK_PPOTRS_LABEL "pzpotrs"
#define SCALAPACK_PPOTRS_TYPE double _Complex
#define SCALAPACK_PPOTRS_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PPOTRS_ASSERT_EQ(actual, expected, label) assert_pzpotrs_eq((actual), (expected), (label))

#include "scalapack_ppotrs_test_template.h"
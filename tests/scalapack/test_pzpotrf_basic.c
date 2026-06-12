#include "../test_common.h"

extern void pzpotrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);

static void assert_pzpotrf_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PPOTRF_FN pzpotrf_
#define SCALAPACK_PPOTRF_LABEL "pzpotrf"
#define SCALAPACK_PPOTRF_TYPE double _Complex
#define SCALAPACK_PPOTRF_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PPOTRF_ASSERT_EQ(actual, expected, label) assert_pzpotrf_eq((actual), (expected), (label))

#include "scalapack_ppotrf_test_template.h"
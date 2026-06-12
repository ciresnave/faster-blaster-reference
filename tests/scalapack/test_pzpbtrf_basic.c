#include "../test_common.h"

extern void pzpbtrf_(const char *uplo, int *n, int *kd, double _Complex *ab, int *iab, int *jab, int *descab, int *info);

static void assert_pzpbtrf_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PPBTRF_FN pzpbtrf_
#define SCALAPACK_PPBTRF_LABEL "pzpbtrf"
#define SCALAPACK_PPBTRF_TYPE double _Complex
#define SCALAPACK_PPBTRF_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PPBTRF_ASSERT_EQ(actual, expected, label) assert_pzpbtrf_eq((actual), (expected), (label))

#include "scalapack_ppbtrf_test_template.h"
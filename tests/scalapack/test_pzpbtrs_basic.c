#include "../test_common.h"

extern void pzpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab,
                     int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pzpbtrs_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PPBTRS_FN pzpbtrs_
#define SCALAPACK_PPBTRS_LABEL "pzpbtrs"
#define SCALAPACK_PPBTRS_TYPE double _Complex
#define SCALAPACK_PPBTRS_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PPBTRS_ASSERT_EQ(actual, expected, label) assert_pzpbtrs_eq((actual), (expected), (label))

#include "scalapack_ppbtrs_test_template.h"
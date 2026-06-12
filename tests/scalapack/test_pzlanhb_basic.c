#include "../test_common.h"

extern double zlanhb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
extern double pzlanhb_(const char *norm, const char *uplo, int *n, int *k, const double _Complex *ab, int *jab,
                       int *descab, double *rwork);

static void assert_pzlanhb_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANHB_FN pzlanhb_
#define SCALAPACK_PLANHB_DIRECT_FN zlanhb_
#define SCALAPACK_PLANHB_LABEL "pzlanhb"
#define SCALAPACK_PLANHB_MATRIX_TYPE double _Complex
#define SCALAPACK_PLANHB_REAL_TYPE double
#define SCALAPACK_PLANHB_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PLANHB_ASSERT_EQ(actual, expected, label) assert_pzlanhb_eq((actual), (expected), (label))

#include "scalapack_planhb_test_template.h"

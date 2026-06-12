#include "../test_common.h"

extern double zlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double _Complex *ab, int *ldab,
                      double *rwork);
extern double pzlantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k,
                       const double _Complex *ab, int *jab, int *descab, double *rwork);

static void assert_pzlantb_eq(double actual, double expected, const char *context) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, context);
}

#define SCALAPACK_PLANTB_FN pzlantb_
#define SCALAPACK_PLANTB_DIRECT_FN zlantb_
#define SCALAPACK_PLANTB_LABEL "pzlantb"
#define SCALAPACK_PLANTB_MATRIX_TYPE double _Complex
#define SCALAPACK_PLANTB_REAL_TYPE double
#define SCALAPACK_PLANTB_VALUE(re, im) ((double _Complex)((double)(re) + (double)(im) * _Complex_I))
#define SCALAPACK_PLANTB_ASSERT_EQ(actual, expected, context) assert_pzlantb_eq((actual), (expected), (context))

#include "scalapack_plantb_test_template.h"

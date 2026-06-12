#include "../test_common.h"

extern void pzherk_(const char *uplo, const char *trans, int *n, int *k, double *alpha, const double _Complex *a,
                    int *ia, int *ja, int *desca, double *beta, double _Complex *c, int *ic, int *jc, int *descc);

static void assert_pzherk_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHERK_FN pzherk_
#define SCALAPACK_PHERK_LABEL "pzherk"
#define SCALAPACK_PHERK_TYPE double _Complex
#define SCALAPACK_PHERK_REAL_TYPE double
#define SCALAPACK_PHERK_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHERK_REAL(value) creal(value)
#define SCALAPACK_PHERK_IMAG(value) cimag(value)
#define SCALAPACK_PHERK_CONJ(value) conj(value)
#define SCALAPACK_PHERK_ASSERT_EQ(actual, expected, label) assert_pzherk_eq((actual), (expected), (label))

#include "scalapack_pherk_test_template.h"

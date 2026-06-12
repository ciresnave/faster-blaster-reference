#include "../test_common.h"

extern void dlarfg_(int *n, double *alpha, double *x, int *incx, double *tau);
extern void pdlarfg_(int *n, double *alpha, int *iax, int *jax, double *x, int *ix, int *jx, int *descx,
                     int *incx, double *tau);

static void assert_pdlarfg_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLARFG_FN pdlarfg_
#define SCALAPACK_PLARFG_DIRECT_FN dlarfg_
#define SCALAPACK_PLARFG_LABEL "pdlarfg"
#define SCALAPACK_PLARFG_VALUE_TYPE double
#define SCALAPACK_PLARFG_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLARFG_ASSERT_EQ(actual, expected, label) assert_pdlarfg_eq((actual), (expected), (label))

#include "scalapack_plarfg_test_template.h"
#include "../test_common.h"

extern void dlarft_(const char *direct, const char *storev, const int *n, const int *k,
                    const double *v, const int *ldv,
                    const double *tau, double *t, const int *ldt);
extern void pdlarft_(const char *direct, const char *storev, int *n, int *k,
                     const double *v, int *iv, int *jv, int *descv,
                     const double *tau, double *t, int *it, int *jt, int *desct);

static void assert_pdlarft_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLARFT_FN pdlarft_
#define SCALAPACK_PLARFT_DIRECT_FN dlarft_
#define SCALAPACK_PLARFT_LABEL "pdlarft"
#define SCALAPACK_PLARFT_VALUE_TYPE double
#define SCALAPACK_PLARFT_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLARFT_ASSERT_EQ(actual, expected, label) assert_pdlarft_eq((actual), (expected), (label))

#include "scalapack_plarft_test_template.h"
#include "../test_common.h"

extern void dlarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                    const int *m, const int *n, const int *k,
                    const double *v, const int *ldv,
                    const double *t, const int *ldt,
                    double *c, const int *ldc,
                    double *work, const int *ldwork);
extern void pdlarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                     int *m, int *n, int *k,
                     const double *v, int *iv, int *jv, int *descv,
                     const double *t, int *it, int *jt, int *desct,
                     double *c, int *ic, int *jc, int *descc,
                     double *work, int *ldwork);

static void assert_pdlarfb_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLARFB_FN pdlarfb_
#define SCALAPACK_PLARFB_DIRECT_FN dlarfb_
#define SCALAPACK_PLARFB_LABEL "pdlarfb"
#define SCALAPACK_PLARFB_VALUE_TYPE double
#define SCALAPACK_PLARFB_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLARFB_ASSERT_EQ(actual, expected, label) assert_pdlarfb_eq((actual), (expected), (label))

#include "scalapack_plarfb_test_template.h"
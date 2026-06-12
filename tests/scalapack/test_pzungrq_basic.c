#include "../test_common.h"

extern void zungrq_(int *m, int *n, int *k, double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void pzungrq_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                     const double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void assert_pzungrq_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PUNGRQ_FN pzungrq_
#define SCALAPACK_PUNGRQ_DIRECT_FN zungrq_
#define SCALAPACK_PUNGRQ_LABEL "pzungrq"
#define SCALAPACK_PUNGRQ_VALUE_TYPE double _Complex
#define SCALAPACK_PUNGRQ_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PUNGRQ_ASSERT_EQ(actual, expected, label) \
    assert_pzungrq_eq((actual), (expected), (label))

#include "scalapack_pungrq_test_template.h"

#include "../test_common.h"

extern void zunglq_(int *m, int *n, int *k, double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void pzunglq_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                     const double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void assert_pzunglq_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PUNGLQ_FN pzunglq_
#define SCALAPACK_PUNGLQ_DIRECT_FN zunglq_
#define SCALAPACK_PUNGLQ_LABEL "pzunglq"
#define SCALAPACK_PUNGLQ_VALUE_TYPE double _Complex
#define SCALAPACK_PUNGLQ_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PUNGLQ_ASSERT_EQ(actual, expected, label) \
    assert_pzunglq_eq((actual), (expected), (label))

#include "scalapack_punglq_test_template.h"

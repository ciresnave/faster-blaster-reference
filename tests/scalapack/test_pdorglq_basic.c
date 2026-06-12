#include "../test_common.h"

extern void dorglq_(int *m, int *n, int *k, double *a, int *lda,
                    const double *tau, double *work, int *lwork, int *info);
extern void pdorglq_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                     const double *tau, double *work, int *lwork, int *info);

static void assert_pdorglq_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PUNGLQ_FN pdorglq_
#define SCALAPACK_PUNGLQ_DIRECT_FN dorglq_
#define SCALAPACK_PUNGLQ_LABEL "pdorglq"
#define SCALAPACK_PUNGLQ_VALUE_TYPE double
#define SCALAPACK_PUNGLQ_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PUNGLQ_ASSERT_EQ(actual, expected, label) assert_pdorglq_eq((actual), (expected), (label))

#include "scalapack_punglq_test_template.h"
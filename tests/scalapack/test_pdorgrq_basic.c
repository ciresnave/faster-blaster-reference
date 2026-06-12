#include "../test_common.h"

extern void dorgrq_(int *m, int *n, int *k, double *a, int *lda,
                    const double *tau, double *work, int *lwork, int *info);
extern void pdorgrq_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
                     const double *tau, double *work, int *lwork, int *info);

static void assert_pdorgrq_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PUNGRQ_FN pdorgrq_
#define SCALAPACK_PUNGRQ_DIRECT_FN dorgrq_
#define SCALAPACK_PUNGRQ_LABEL "pdorgrq"
#define SCALAPACK_PUNGRQ_VALUE_TYPE double
#define SCALAPACK_PUNGRQ_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PUNGRQ_ASSERT_EQ(actual, expected, label) assert_pdorgrq_eq((actual), (expected), (label))

#include "scalapack_pungrq_test_template.h"
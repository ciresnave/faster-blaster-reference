#include "../test_common.h"

extern void dormlq_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda,
                    const double *tau, double *c, int *ldc, double *work, int *lwork, int *info);
extern void pdormlq_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc,
                     int *descc, double *work, int *lwork, int *info);

static void assert_pdormlq_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PUNMLQ_FN pdormlq_
#define SCALAPACK_PUNMLQ_DIRECT_FN dormlq_
#define SCALAPACK_PUNMLQ_LABEL "pdormlq"
#define SCALAPACK_PUNMLQ_VALUE_TYPE double
#define SCALAPACK_PUNMLQ_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PUNMLQ_ASSERT_EQ(actual, expected, label) assert_pdormlq_eq((actual), (expected), (label))

#include "scalapack_punmlq_test_template.h"
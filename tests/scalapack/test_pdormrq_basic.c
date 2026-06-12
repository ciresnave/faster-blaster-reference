#include "../test_common.h"

extern void dormrq_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda,
                    const double *tau, double *c, int *ldc, double *work, int *lwork, int *info);
extern void pdormrq_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc,
                     int *descc, double *work, int *lwork, int *info);

static void assert_pdormrq_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PUNMRQ_FN pdormrq_
#define SCALAPACK_PUNMRQ_DIRECT_FN dormrq_
#define SCALAPACK_PUNMRQ_LABEL "pdormrq"
#define SCALAPACK_PUNMRQ_VALUE_TYPE double
#define SCALAPACK_PUNMRQ_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PUNMRQ_ASSERT_EQ(actual, expected, label) assert_pdormrq_eq((actual), (expected), (label))

#include "scalapack_punmrq_test_template.h"
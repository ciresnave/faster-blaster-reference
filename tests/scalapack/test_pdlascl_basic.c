#include "../test_common.h"

extern void dlascl_(char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n,
                    double *a, int *lda, int *info);
extern void pdlascl_(const char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n,
                     double *a, int *ia, int *ja, int *desca, int *info);

static void assert_pdlascl_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLASCL_FN pdlascl_
#define SCALAPACK_PLASCL_DIRECT_FN dlascl_
#define SCALAPACK_PLASCL_LABEL "pdlascl"
#define SCALAPACK_PLASCL_REAL_TYPE double
#define SCALAPACK_PLASCL_VALUE_TYPE double
#define SCALAPACK_PLASCL_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLASCL_ASSERT_EQ(actual, expected, label) assert_pdlascl_eq((actual), (expected), (label))

#include "scalapack_plascl_test_template.h"
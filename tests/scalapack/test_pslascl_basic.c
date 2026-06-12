#include "../test_common.h"

extern void slascl_(char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n,
                    float *a, int *lda, int *info);
extern void pslascl_(const char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n,
                     float *a, int *ia, int *ja, int *desca, int *info);

static void assert_pslascl_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLASCL_FN pslascl_
#define SCALAPACK_PLASCL_DIRECT_FN slascl_
#define SCALAPACK_PLASCL_LABEL "pslascl"
#define SCALAPACK_PLASCL_REAL_TYPE float
#define SCALAPACK_PLASCL_VALUE_TYPE float
#define SCALAPACK_PLASCL_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLASCL_ASSERT_EQ(actual, expected, label) assert_pslascl_eq((actual), (expected), (label))

#include "scalapack_plascl_test_template.h"
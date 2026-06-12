#include "../test_common.h"

extern void pztrmm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
                    double _Complex *b, int *ib, int *jb, int *descb);

static void assert_pztrmm_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PTRMM_FN pztrmm_
#define SCALAPACK_PTRMM_LABEL "pztrmm"
#define SCALAPACK_PTRMM_TYPE double _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PTRMM_ASSERT_EQ(actual, expected, label) assert_pztrmm_eq((actual), (expected), (label))

#include "scalapack_ptrmm_test_template.h"

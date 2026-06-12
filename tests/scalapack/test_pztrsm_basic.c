#include "../test_common.h"

extern void pztrsm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
                    double _Complex *b, int *ib, int *jb, int *descb);

static void assert_pztrsm_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PTRSM_FN pztrsm_
#define SCALAPACK_PTRSM_LABEL "pztrsm"
#define SCALAPACK_PTRSM_TYPE double _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PTRSM_ASSERT_EQ(actual, expected, label) assert_pztrsm_eq((actual), (expected), (label))

#include "scalapack_ptrsm_test_template.h"

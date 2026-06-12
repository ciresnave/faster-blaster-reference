#include "../test_common.h"

extern void pzgemm_(const char *transa, const char *transb, int *m, int *n, int *k, double _Complex *alpha,
                    const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib,
                    int *jb, int *descb, double _Complex *beta, double _Complex *c, int *ic, int *jc,
                    int *descc);

static void assert_pzgemm_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGEMM_FN pzgemm_
#define SCALAPACK_PGEMM_LABEL "pzgemm"
#define SCALAPACK_PGEMM_TYPE double _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PGEMM_ASSERT_EQ(actual, expected, label) assert_pzgemm_eq((actual), (expected), (label))

#include "scalapack_pgemm_test_template.h"

#include "../test_common.h"

extern void pdgemm_(const char *transa, const char *transb, int *m, int *n, int *k, double *alpha,
                    const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb,
                    int *descb, double *beta, double *c, int *ic, int *jc, int *descc);

#define SCALAPACK_PGEMM_FN pdgemm_
#define SCALAPACK_PGEMM_LABEL "pdgemm"
#define SCALAPACK_PGEMM_TYPE double
#define SCALAPACK_PVALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGEMM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pgemm_test_template.h"

#include "../test_common.h"

extern void pdtrsm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    double *alpha, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb,
                    int *descb);

#define SCALAPACK_PTRSM_FN pdtrsm_
#define SCALAPACK_PTRSM_LABEL "pdtrsm"
#define SCALAPACK_PTRSM_TYPE double
#define SCALAPACK_PVALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PTRSM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_ptrsm_test_template.h"

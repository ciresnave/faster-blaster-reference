#include "../test_common.h"

extern void pdtrmm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    double *alpha, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb,
                    int *descb);

#define SCALAPACK_PTRMM_FN pdtrmm_
#define SCALAPACK_PTRMM_LABEL "pdtrmm"
#define SCALAPACK_PTRMM_TYPE double
#define SCALAPACK_PVALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PTRMM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_ptrmm_test_template.h"

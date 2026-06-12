#include "../test_common.h"

extern void pdsymm(const char *side, const char *uplo, int *m, int *n, double *alpha,
                   const double *a, int *ia, int *ja, int *desca, const double *b, int *ib,
                   int *jb, int *descb, double *beta, double *c, int *ic, int *jc, int *descc);

#define SCALAPACK_PSYMM_FN pdsymm
#define SCALAPACK_PSYMM_LABEL "pdsymm"
#define SCALAPACK_PSYMM_TYPE double
#define SCALAPACK_PSYMM_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYMM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psymm_test_template.h"
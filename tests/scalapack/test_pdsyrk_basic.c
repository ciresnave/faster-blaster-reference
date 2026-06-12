#include "../test_common.h"

extern void pdsyrk(const char *uplo, const char *trans, int *n, int *k, double *alpha,
                   const double *a, int *ia, int *ja, int *desca, double *beta, double *c,
                   int *ic, int *jc, int *descc);

#define SCALAPACK_PSYRK_FN pdsyrk
#define SCALAPACK_PSYRK_LABEL "pdsyrk"
#define SCALAPACK_PSYRK_TYPE double
#define SCALAPACK_PSYRK_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYRK_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psyrk_test_template.h"
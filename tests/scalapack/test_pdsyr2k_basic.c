#include "../test_common.h"

extern void pdsyr2k(const char *uplo, const char *trans, int *n, int *k, double *alpha,
                    const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb,
                    int *descb, double *beta, double *c, int *ic, int *jc, int *descc);

#define SCALAPACK_PSYR2K_FN pdsyr2k
#define SCALAPACK_PSYR2K_LABEL "pdsyr2k"
#define SCALAPACK_PSYR2K_TYPE double
#define SCALAPACK_PSYR2K_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYR2K_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psyr2k_test_template.h"
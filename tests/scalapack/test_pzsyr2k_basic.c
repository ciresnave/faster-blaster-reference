#include "../test_common.h"

extern void pzsyr2k(const char *uplo, const char *trans, int *n, int *k, double _Complex *alpha,
                    const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib,
                    int *jb, int *descb, double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);

static void assert_pzsyr2k_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PSYR2K_FN pzsyr2k
#define SCALAPACK_PSYR2K_LABEL "pzsyr2k"
#define SCALAPACK_PSYR2K_TYPE double _Complex
#define SCALAPACK_PSYR2K_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYR2K_ASSERT_EQ(actual, expected, label) assert_pzsyr2k_eq((actual), (expected), (label))

#include "scalapack_psyr2k_test_template.h"

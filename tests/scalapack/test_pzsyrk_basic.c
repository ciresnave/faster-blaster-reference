#include "../test_common.h"

extern void pzsyrk(const char *uplo, const char *trans, int *n, int *k, double _Complex *alpha,
                   const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *beta,
                   double _Complex *c, int *ic, int *jc, int *descc);

static void assert_pzsyrk_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PSYRK_FN pzsyrk
#define SCALAPACK_PSYRK_LABEL "pzsyrk"
#define SCALAPACK_PSYRK_TYPE double _Complex
#define SCALAPACK_PSYRK_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYRK_ASSERT_EQ(actual, expected, label) assert_pzsyrk_eq((actual), (expected), (label))

#include "scalapack_psyrk_test_template.h"

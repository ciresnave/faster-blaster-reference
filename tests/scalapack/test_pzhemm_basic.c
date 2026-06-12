#include "../test_common.h"

extern void pzhemm_(const char *side, const char *uplo, int *m, int *n, double _Complex *alpha,
                    const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb,
                    int *descb, double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);

static void assert_pzhemm_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHEMM_FN pzhemm_
#define SCALAPACK_PHEMM_LABEL "pzhemm"
#define SCALAPACK_PHEMM_TYPE double _Complex
#define SCALAPACK_PHEMM_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEMM_REAL(value) creal(value)
#define SCALAPACK_PHEMM_CONJ(value) conj(value)
#define SCALAPACK_PHEMM_ASSERT_EQ(actual, expected, label) assert_pzhemm_eq((actual), (expected), (label))

#include "scalapack_phemm_test_template.h"

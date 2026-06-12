#include "../test_common.h"

extern void zlascl_(char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n,
                    double _Complex *a, int *lda, int *info);
extern void pzlascl_(const char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n,
                     double _Complex *a, int *ia, int *ja, int *desca, int *info);

static void assert_pzlascl_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLASCL_FN pzlascl_
#define SCALAPACK_PLASCL_DIRECT_FN zlascl_
#define SCALAPACK_PLASCL_LABEL "pzlascl"
#define SCALAPACK_PLASCL_REAL_TYPE double
#define SCALAPACK_PLASCL_VALUE_TYPE double _Complex
#define SCALAPACK_PLASCL_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLASCL_ASSERT_EQ(actual, expected, label) \
    assert_pzlascl_eq((actual), (expected), (label))

#include "scalapack_plascl_test_template.h"

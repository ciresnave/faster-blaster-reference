#include "../test_common.h"

extern void pzlaset_(const char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta,
                     double _Complex *a, int *ia, int *ja, int *desca);
extern void pzlaset(const char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta,
                    double _Complex *a, int *ia, int *ja, int *desca);

static void assert_pzlaset_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLASET_FN pzlaset_
#define SCALAPACK_PLASET_ALIAS_FN pzlaset
#define SCALAPACK_PLASET_LABEL "pzlaset"
#define SCALAPACK_PLASET_VALUE_TYPE double _Complex
#define SCALAPACK_PLASET_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLASET_ASSERT_EQ(actual, expected, label) assert_pzlaset_eq((actual), (expected), (label))

#include "scalapack_plaset_alias_test_template.h"
#include "../test_common.h"

extern void pdlaset_(const char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *ia, int *ja,
                     int *desca);
extern void pdlaset(const char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *ia, int *ja,
                    int *desca);

#define SCALAPACK_PLASET_FN pdlaset_
#define SCALAPACK_PLASET_ALIAS_FN pdlaset
#define SCALAPACK_PLASET_LABEL "pdlaset"
#define SCALAPACK_PLASET_VALUE_TYPE double
#define SCALAPACK_PLASET_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLASET_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_plaset_alias_test_template.h"
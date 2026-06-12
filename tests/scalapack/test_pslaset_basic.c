#include "../test_common.h"

extern void pslaset_(const char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *ia, int *ja,
                     int *desca);
extern void pslaset(const char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *ia, int *ja,
                    int *desca);

#define SCALAPACK_PLASET_FN pslaset_
#define SCALAPACK_PLASET_ALIAS_FN pslaset
#define SCALAPACK_PLASET_LABEL "pslaset"
#define SCALAPACK_PLASET_VALUE_TYPE float
#define SCALAPACK_PLASET_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLASET_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_plaset_alias_test_template.h"
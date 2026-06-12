#include "../test_common.h"

extern void pdlap2e_(int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                     double *b, int *ib, int *jb, int *descb, int *info);
extern void pdlap2e(int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                    double *b, int *ib, int *jb, int *descb, int *info);

#define SCALAPACK_PLAP2E_FN pdlap2e_
#define SCALAPACK_PLAP2E_ALIAS_FN pdlap2e
#define SCALAPACK_PLAP2E_LABEL "pdlap2e"
#define SCALAPACK_PLAP2E_VALUE_TYPE double
#define SCALAPACK_PLAP2E_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLAP2E_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_plap2e_test_template.h"
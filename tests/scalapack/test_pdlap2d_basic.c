#include "../test_common.h"

extern void pdlap2d_(int *m, int *n, const double *a, int *lda, double *b, int *ib, int *jb, int *descb);
extern void pdlap2d(int *m, int *n, const double *a, int *lda, double *b, int *ib, int *jb, int *descb);

#define SCALAPACK_PLAP2D_FN pdlap2d_
#define SCALAPACK_PLAP2D_ALIAS_FN pdlap2d
#define SCALAPACK_PLAP2D_LABEL "pdlap2d"
#define SCALAPACK_PLAP2D_VALUE_TYPE double
#define SCALAPACK_PLAP2D_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLAP2D_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_plap2d_real_alias_test_template.h"
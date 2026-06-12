#include "../test_common.h"

extern void pslap2d_(int *m, int *n, const float *a, int *lda, float *b, int *ib, int *jb, int *descb);
extern void pslap2d(int *m, int *n, const float *a, int *lda, float *b, int *ib, int *jb, int *descb);

#define SCALAPACK_PLAP2D_FN pslap2d_
#define SCALAPACK_PLAP2D_ALIAS_FN pslap2d
#define SCALAPACK_PLAP2D_LABEL "pslap2d"
#define SCALAPACK_PLAP2D_VALUE_TYPE float
#define SCALAPACK_PLAP2D_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLAP2D_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_plap2d_real_alias_test_template.h"
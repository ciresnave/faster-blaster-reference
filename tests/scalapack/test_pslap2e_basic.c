#include "../test_common.h"

extern void pslap2e_(int *m, int *n, const float *a, int *ia, int *ja, int *desca,
                     float *b, int *ib, int *jb, int *descb, int *info);
extern void pslap2e(int *m, int *n, const float *a, int *ia, int *ja, int *desca,
                    float *b, int *ib, int *jb, int *descb, int *info);

#define SCALAPACK_PLAP2E_FN pslap2e_
#define SCALAPACK_PLAP2E_ALIAS_FN pslap2e
#define SCALAPACK_PLAP2E_LABEL "pslap2e"
#define SCALAPACK_PLAP2E_VALUE_TYPE float
#define SCALAPACK_PLAP2E_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLAP2E_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_plap2e_test_template.h"
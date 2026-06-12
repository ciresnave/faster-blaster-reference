#include "../test_common.h"

extern void pslartg_(float *f, float *g, float *cs, float *sn, float *r, int *ictxt);
extern void pslartg(float *f, float *g, float *cs, float *sn, float *r, int *ictxt);

#define SCALAPACK_PLARTG_FN pslartg_
#define SCALAPACK_PLARTG_ALIAS_FN pslartg
#define SCALAPACK_PLARTG_LABEL "pslartg"
#define SCALAPACK_PLARTG_REAL_TYPE float
#define SCALAPACK_PLARTG_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_plartg_real_alias_test_template.h"
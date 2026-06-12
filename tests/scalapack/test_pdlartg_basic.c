#include "../test_common.h"

extern void pdlartg_(double *f, double *g, double *cs, double *sn, double *r, int *ictxt);
extern void pdlartg(double *f, double *g, double *cs, double *sn, double *r, int *ictxt);

#define SCALAPACK_PLARTG_FN pdlartg_
#define SCALAPACK_PLARTG_ALIAS_FN pdlartg
#define SCALAPACK_PLARTG_LABEL "pdlartg"
#define SCALAPACK_PLARTG_REAL_TYPE double
#define SCALAPACK_PLARTG_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_plartg_real_alias_test_template.h"
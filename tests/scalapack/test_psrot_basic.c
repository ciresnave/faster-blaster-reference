#include "../test_common.h"

extern void psrot_(int *n, float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy,
                   int *descy, int *incy, float *c, float *s);
extern void psrot(int *n, float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy,
                  int *descy, int *incy, float *c, float *s);

#define SCALAPACK_PROT_FN psrot_
#define SCALAPACK_PROT_ALIAS_FN psrot
#define SCALAPACK_PROT_LABEL "psrot"
#define SCALAPACK_PROT_TYPE float
#define SCALAPACK_PROT_VALUE(value) ((float)(value))
#define SCALAPACK_PROT_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_prot_alias_test_template.h"
#include "../test_common.h"

extern void pdrot_(int *n, double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy,
                   int *descy, int *incy, double *c, double *s);
extern void pdrot(int *n, double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy,
                  int *descy, int *incy, double *c, double *s);

#define SCALAPACK_PROT_FN pdrot_
#define SCALAPACK_PROT_ALIAS_FN pdrot
#define SCALAPACK_PROT_LABEL "pdrot"
#define SCALAPACK_PROT_TYPE double
#define SCALAPACK_PROT_VALUE(value) ((double)(value))
#define SCALAPACK_PROT_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_prot_alias_test_template.h"
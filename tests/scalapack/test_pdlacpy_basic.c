#include "../test_common.h"

extern void dlacpy_(char *uplo, int *m, int *n, double *a, int *lda, double *b, int *ldb);
extern void pdlacpy_(const char *uplo, int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                     double *b, int *ib, int *jb, int *descb);

#define SCALAPACK_PLACPY_FN pdlacpy_
#define SCALAPACK_PLACPY_DIRECT_FN dlacpy_
#define SCALAPACK_PLACPY_LABEL "pdlacpy"
#define SCALAPACK_PLACPY_TYPE double
#define SCALAPACK_PLACPY_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLACPY_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_placpy_test_template.h"
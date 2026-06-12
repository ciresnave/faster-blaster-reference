#include "../test_common.h"

extern void dsygst_(int *itype, char *uplo, int *n, double *a, int *lda, const double *b, int *ldb, int *info);
extern void pdsygst_(int *itype, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b,
                     int *ib, int *jb, int *descb, double *scale, int *info);

#define SCALAPACK_PSYGST_FN pdsygst_
#define SCALAPACK_PSYGST_DIRECT_FN dsygst_
#define SCALAPACK_PSYGST_LABEL "pdsygst"
#define SCALAPACK_PSYGST_TYPE double
#define SCALAPACK_PSYGST_REAL_TYPE double
#define SCALAPACK_PSYGST_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYGST_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PSYGST_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psygst_test_template.h"
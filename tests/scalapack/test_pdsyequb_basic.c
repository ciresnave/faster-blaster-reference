#include "../test_common.h"

extern void pdsyequb_(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca,
                      double *s, double *scond, double *amax, double *work, int *info);

#define SCALAPACK_PSYEQUB_FN pdsyequb_
#define SCALAPACK_PSYEQUB_LABEL "pdsyequb"
#define SCALAPACK_PSYEQUB_REAL_TYPE double
#define SCALAPACK_PSYEQUB_VALUE(value) value
#define SCALAPACK_PSYEQUB_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_psyequb_real_test_template.h"

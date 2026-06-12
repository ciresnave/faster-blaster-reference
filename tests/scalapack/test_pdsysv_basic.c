#include "../test_common.h"

extern void pdsysv_(const char *uplo, int *n, int *nrhs, double *a,
                    int *ia, int *ja, int *desca, int *ipiv,
                    double *b, int *ib, int *jb, int *descb,
                    double *work, int *lwork, int *info);

static void assert_pdsysv_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PSYSV_FN pdsysv_
#define SCALAPACK_PSYSV_LABEL "pdsysv"
#define SCALAPACK_PSYSV_TYPE double
#define SCALAPACK_PSYSV_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PSYSV_ASSERT_EQ(actual, expected, label) assert_pdsysv_eq((actual), (expected), (label))

#include "scalapack_psysv_test_template.h"
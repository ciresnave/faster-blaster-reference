#include "../test_common.h"

extern void pcsysv_(const char *uplo, int *n, int *nrhs, float _Complex *a,
                    int *ia, int *ja, int *desca, int *ipiv,
                    float _Complex *b, int *ib, int *jb, int *descb,
                    float _Complex *work, int *lwork, int *info);

static void assert_pcsysv_eq(float _Complex actual, float _Complex expected,
                             const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PSYSV_FN pcsysv_
#define SCALAPACK_PSYSV_LABEL "pcsysv"
#define SCALAPACK_PSYSV_TYPE float _Complex
#define SCALAPACK_PSYSV_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYSV_ASSERT_EQ(actual, expected, label) assert_pcsysv_eq((actual), (expected), (label))

#include "scalapack_psysv_test_template.h"
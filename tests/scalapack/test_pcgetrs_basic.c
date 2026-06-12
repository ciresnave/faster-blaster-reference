#include "../test_common.h"

extern void pcgetrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pcgetrs_(const char *trans, int *n, int *nrhs,
                     const float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pcgetrs_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define PGETRS_LABEL "pcgetrs"
#define PGETRS_TYPE float _Complex
#define PGETRS_MAKE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define PGETRS_ASSERT_EQ(actual, expected, label) assert_pcgetrs_eq((actual), (expected), (label))
#define PGETRS_ADJOINT(value) conjf(value)
#define PGETRS_ADJOINT_TRANS 'C'
#define PGETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) \
    pcgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))
#define PGETRS_CALL(trans, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info) \
    pcgetrs_((trans), (n), (nrhs), (a), (ia), (ja), (desca), (ipiv), (b), (ib), (jb), (descb), (info))

#include "scalapack_pgetrs_test_template.h"

#include "../test_common.h"

extern void pzgetrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pzgetrs_(const char *trans, int *n, int *nrhs,
                     const double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pzgetrs_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define PGETRS_LABEL "pzgetrs"
#define PGETRS_TYPE double _Complex
#define PGETRS_MAKE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define PGETRS_ASSERT_EQ(actual, expected, label) assert_pzgetrs_eq((actual), (expected), (label))
#define PGETRS_ADJOINT(value) conj(value)
#define PGETRS_ADJOINT_TRANS 'C'
#define PGETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) \
    pzgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))
#define PGETRS_CALL(trans, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info) \
    pzgetrs_((trans), (n), (nrhs), (a), (ia), (ja), (desca), (ipiv), (b), (ib), (jb), (descb), (info))

#include "scalapack_pgetrs_test_template.h"

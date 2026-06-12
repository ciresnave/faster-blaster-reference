#include "../test_common.h"

extern void pdgetrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pdgetrs_(const char *trans, int *n, int *nrhs,
                     const double *a, int *ia, int *ja, int *desca, int *ipiv,
                     double *b, int *ib, int *jb, int *descb, int *info);

#define PGETRS_LABEL "pdgetrs"
#define PGETRS_TYPE double
#define PGETRS_MAKE(real_part, imag_part) ((double)(real_part))
#define PGETRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define PGETRS_ADJOINT(value) (value)
#define PGETRS_ADJOINT_TRANS 'T'
#define PGETRF_CALL(m, n, a, ia, ja, desca, ipiv, info) \
    pdgetrf_((m), (n), (a), (ia), (ja), (desca), (ipiv), (info))
#define PGETRS_CALL(trans, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info) \
    pdgetrs_((trans), (n), (nrhs), (a), (ia), (ja), (desca), (ipiv), (b), (ib), (jb), (descb), (info))

#include "scalapack_pgetrs_test_template.h"

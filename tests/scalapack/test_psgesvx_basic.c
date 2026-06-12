#include "../test_common.h"

extern void psgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                     float *a, int *ia, int *ja, int *desca,
                     float *af, int *iaf, int *jaf, int *descaf, int *ipiv,
                     char *equed, float *r, float *c,
                     float *b, int *ib, int *jb, int *descb,
                     float *x, int *ix, int *jx, int *descx,
                     float *rcond, float *ferr, float *berr,
                     float *work, int *iwork, int *info);

#define SCALAPACK_PGESVX_LABEL "psgesvx"
#define SCALAPACK_PGESVX_TYPE float
#define SCALAPACK_PGESVX_REAL_TYPE float
#define SCALAPACK_PGESVX_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGESVX_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define SCALAPACK_PGESVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define SCALAPACK_PGESVX_CALL(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, rwork, iwork, info) \
    psgesvx_((fact), (trans), (n), (nrhs), (a), (ia), (ja), (desca), (af), (iaf), (jaf), (descaf), (ipiv), (equed), (r), (c), (b), (ib), (jb), (descb), (x), (ix), (jx), (descx), (rcond), (ferr), (berr), (work), (iwork), (info))

#include "scalapack_pgesvx_test_template.h"
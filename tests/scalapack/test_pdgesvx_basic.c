#include "../test_common.h"

extern void pdgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                     double *a, int *ia, int *ja, int *desca,
                     double *af, int *iaf, int *jaf, int *descaf, int *ipiv,
                     char *equed, double *r, double *c,
                     double *b, int *ib, int *jb, int *descb,
                     double *x, int *ix, int *jx, int *descx,
                     double *rcond, double *ferr, double *berr,
                     double *work, int *iwork, int *info);

#define SCALAPACK_PGESVX_LABEL "pdgesvx"
#define SCALAPACK_PGESVX_TYPE double
#define SCALAPACK_PGESVX_REAL_TYPE double
#define SCALAPACK_PGESVX_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGESVX_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGESVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGESVX_CALL(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, rwork, iwork, info) \
    pdgesvx_((fact), (trans), (n), (nrhs), (a), (ia), (ja), (desca), (af), (iaf), (jaf), (descaf), (ipiv), (equed), (r), (c), (b), (ib), (jb), (descb), (x), (ix), (jx), (descx), (rcond), (ferr), (berr), (work), (iwork), (info))

#include "scalapack_pgesvx_test_template.h"
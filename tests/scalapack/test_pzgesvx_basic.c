#include "../test_common.h"

extern void pzgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                     double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *af, int *iaf, int *jaf, int *descaf,
                     int *ipiv, char *equed, double *r, double *c,
                     double _Complex *b, int *ib, int *jb, int *descb,
                     double _Complex *x, int *ix, int *jx, int *descx,
                     double *rcond, double *ferr, double *berr,
                     double _Complex *work, double *rwork, int *info);

static void assert_pzgesvx_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGESVX_LABEL "pzgesvx"
#define SCALAPACK_PGESVX_TYPE double _Complex
#define SCALAPACK_PGESVX_REAL_TYPE double
#define SCALAPACK_PGESVX_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGESVX_ASSERT_EQ(actual, expected, label) assert_pzgesvx_eq((actual), (expected), (label))
#define SCALAPACK_PGESVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGESVX_CALL(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, rwork, iwork, info) \
    pzgesvx_((fact), (trans), (n), (nrhs), (a), (ia), (ja), (desca), (af), (iaf), (jaf), (descaf), (ipiv), (equed), (r), (c), (b), (ib), (jb), (descb), (x), (ix), (jx), (descx), (rcond), (ferr), (berr), (work), (rwork), (info))

#include "scalapack_pgesvx_test_template.h"
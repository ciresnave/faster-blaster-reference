#include "../test_common.h"

extern void pcgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                     float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *af, int *iaf, int *jaf, int *descaf,
                     int *ipiv, char *equed, float *r, float *c,
                     float _Complex *b, int *ib, int *jb, int *descb,
                     float _Complex *x, int *ix, int *jx, int *descx,
                     float *rcond, float *ferr, float *berr,
                     float _Complex *work, float *rwork, int *info);

static void assert_pcgesvx_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PGESVX_LABEL "pcgesvx"
#define SCALAPACK_PGESVX_TYPE float _Complex
#define SCALAPACK_PGESVX_REAL_TYPE float
#define SCALAPACK_PGESVX_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGESVX_ASSERT_EQ(actual, expected, label) assert_pcgesvx_eq((actual), (expected), (label))
#define SCALAPACK_PGESVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define SCALAPACK_PGESVX_CALL(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, rwork, iwork, info) \
    pcgesvx_((fact), (trans), (n), (nrhs), (a), (ia), (ja), (desca), (af), (iaf), (jaf), (descaf), (ipiv), (equed), (r), (c), (b), (ib), (jb), (descb), (x), (ix), (jx), (descx), (rcond), (ferr), (berr), (work), (rwork), (info))

#include "scalapack_pgesvx_test_template.h"
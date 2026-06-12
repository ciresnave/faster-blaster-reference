#include "../test_common.h"

extern void pcposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                     float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *af, int *iaf, int *jaf, int *descaf,
                     char *equed, float *s,
                     float _Complex *b, int *ib, int *jb, int *descb,
                     float _Complex *x, int *ix, int *jx, int *descx,
                     float *rcond, float *ferr, float *berr,
                     float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);

static void assert_pcposvx_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PPOSVX_FN pcposvx_
#define SCALAPACK_PPOSVX_LABEL "pcposvx"
#define SCALAPACK_PPOSVX_TYPE float _Complex
#define SCALAPACK_PPOSVX_REAL_TYPE float
#define SCALAPACK_PPOSVX_WORK_TYPE float _Complex
#define SCALAPACK_PPOSVX_AUX_TYPE float
#define SCALAPACK_PPOSVX_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PPOSVX_ASSERT_EQ(actual, expected, label) assert_pcposvx_eq((actual), (expected), (label))
#define SCALAPACK_PPOSVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PPOSVX_CALL(...) pcposvx_(__VA_ARGS__)

#include "scalapack_pposvx_test_template.h"
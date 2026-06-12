#include "../test_common.h"

extern void psposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                     float *a, int *ia, int *ja, int *desca,
                     float *af, int *iaf, int *jaf, int *descaf,
                     char *equed, float *s,
                     float *b, int *ib, int *jb, int *descb,
                     float *x, int *ix, int *jx, int *descx,
                     float *rcond, float *ferr, float *berr,
                     float *work, int *lwork, int *iwork, int *liwork, int *info);

static void assert_psposvx_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPOSVX_FN psposvx_
#define SCALAPACK_PPOSVX_LABEL "psposvx"
#define SCALAPACK_PPOSVX_TYPE float
#define SCALAPACK_PPOSVX_REAL_TYPE float
#define SCALAPACK_PPOSVX_WORK_TYPE float
#define SCALAPACK_PPOSVX_AUX_TYPE int
#define SCALAPACK_PPOSVX_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOSVX_ASSERT_EQ(actual, expected, label) assert_psposvx_eq((actual), (expected), (label))
#define SCALAPACK_PPOSVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PPOSVX_CALL(...) psposvx_(__VA_ARGS__)

#include "scalapack_pposvx_test_template.h"
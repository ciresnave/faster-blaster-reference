#include "../test_common.h"
#include <blas_reference.h>

static void assert_dgecon_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GECON_FN dgecon_
#define GECON_LABEL "dgecon_"
#define GECON_MATRIX_TYPE double
#define GECON_REAL_TYPE double
#define GECON_WORK_TYPE double
#define GECON_A_VALUE(real_part, imag_part) ((double)(real_part))
#define GECON_ASSERT_NEAR(actual, expected, label) assert_dgecon_near((actual), (expected), (label))
#define GECON_DECLARE_AUX_WORK(name, size) int name[size]
#define GECON_CALL(norm, n, a, lda, anorm, rcond, work, aux_work, info)                                                \
    dgecon_((norm), (n), (a), (lda), (anorm), (rcond), (work), (aux_work), (info))

#include "gecon_test_template.h"

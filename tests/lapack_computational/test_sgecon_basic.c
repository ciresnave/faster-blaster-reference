#include "../test_common.h"
#include <blas_reference.h>

static void assert_sgecon_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GECON_FN sgecon_
#define GECON_LABEL "sgecon_"
#define GECON_MATRIX_TYPE float
#define GECON_REAL_TYPE float
#define GECON_WORK_TYPE float
#define GECON_A_VALUE(real_part, imag_part) ((float)(real_part))
#define GECON_ASSERT_NEAR(actual, expected, label) assert_sgecon_near((actual), (expected), (label))
#define GECON_DECLARE_AUX_WORK(name, size) int name[size]
#define GECON_CALL(norm, n, a, lda, anorm, rcond, work, aux_work, info)                                                \
    sgecon_((norm), (n), (a), (lda), (anorm), (rcond), (work), (aux_work), (info))

#include "gecon_test_template.h"

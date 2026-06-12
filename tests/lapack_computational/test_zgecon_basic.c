#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgecon_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GECON_FN zgecon_
#define GECON_LABEL "zgecon_"
#define GECON_MATRIX_TYPE double _Complex
#define GECON_REAL_TYPE double
#define GECON_WORK_TYPE double _Complex
#define GECON_A_VALUE(real_part, imag_part) ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define GECON_ASSERT_NEAR(actual, expected, label) assert_zgecon_near((actual), (expected), (label))
#define GECON_DECLARE_AUX_WORK(name, size) double name[size]
#define GECON_CALL(norm, n, a, lda, anorm, rcond, work, aux_work, info)                                                \
    zgecon_((norm), (n), (a), (lda), (anorm), (rcond), (work), (aux_work), (info))

#include "gecon_test_template.h"

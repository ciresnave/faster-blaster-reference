#include <math.h>

#ifndef GERFS_LABEL
#error "GERFS_LABEL must be defined before including gerfs_complex_test_template.h"
#endif

#ifndef GERFS_REAL_TYPE
#error "GERFS_REAL_TYPE must be defined before including gerfs_complex_test_template.h"
#endif

#ifndef GERFS_COMPLEX_TYPE
#error "GERFS_COMPLEX_TYPE must be defined before including gerfs_complex_test_template.h"
#endif

#ifndef GERFS_CALL
#error "GERFS_CALL must be defined before including gerfs_complex_test_template.h"
#endif

#ifndef GERFS_VALUE
#error "GERFS_VALUE must be defined before including gerfs_complex_test_template.h"
#endif

#ifndef GERFS_ASSERT_REAL_EQ
#error "GERFS_ASSERT_REAL_EQ must be defined before including gerfs_complex_test_template.h"
#endif

static void GERFS_TEST_INVALID_TRANS(void) {
    char trans = 'Q';
    int n = 1;
    int nrhs = 1;
    GERFS_COMPLEX_TYPE a[1] = {GERFS_VALUE(1.0, 0.0)};
    int lda = 1;
    GERFS_COMPLEX_TYPE af[1] = {GERFS_VALUE(1.0, 0.0)};
    int ldaf = 1;
    int ipiv[1] = {1};
    GERFS_COMPLEX_TYPE b[1] = {GERFS_VALUE(1.0, 0.0)};
    int ldb = 1;
    GERFS_COMPLEX_TYPE x[1] = {GERFS_VALUE(1.0, 0.0)};
    int ldx = 1;
    GERFS_REAL_TYPE ferr[1] = {(GERFS_REAL_TYPE)0};
    GERFS_REAL_TYPE berr[1] = {(GERFS_REAL_TYPE)0};
    GERFS_COMPLEX_TYPE work[1] = {GERFS_VALUE(0.0, 0.0)};
    GERFS_REAL_TYPE rwork[1] = {(GERFS_REAL_TYPE)0};
    int info = 0;

    TEST_CASE(GERFS_LABEL ": rejects invalid trans");
    GERFS_CALL(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(-1, info, GERFS_LABEL " invalid trans info");
}

static void GERFS_TEST_NEGATIVE_N(void) {
    char trans = 'N';
    int n = -1;
    int nrhs = 1;
    GERFS_COMPLEX_TYPE a[1] = {GERFS_VALUE(1.0, 0.0)};
    int lda = 1;
    GERFS_COMPLEX_TYPE af[1] = {GERFS_VALUE(1.0, 0.0)};
    int ldaf = 1;
    int ipiv[1] = {1};
    GERFS_COMPLEX_TYPE b[1] = {GERFS_VALUE(1.0, 0.0)};
    int ldb = 1;
    GERFS_COMPLEX_TYPE x[1] = {GERFS_VALUE(1.0, 0.0)};
    int ldx = 1;
    GERFS_REAL_TYPE ferr[1] = {(GERFS_REAL_TYPE)0};
    GERFS_REAL_TYPE berr[1] = {(GERFS_REAL_TYPE)0};
    GERFS_COMPLEX_TYPE work[1] = {GERFS_VALUE(0.0, 0.0)};
    GERFS_REAL_TYPE rwork[1] = {(GERFS_REAL_TYPE)0};
    int info = 0;

    TEST_CASE(GERFS_LABEL ": rejects negative n");
    GERFS_CALL(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(-2, info, GERFS_LABEL " negative n info");
}

static void GERFS_TEST_INVALID_LDA(void) {
    char trans = 'N';
    int n = 2;
    int nrhs = 1;
    GERFS_COMPLEX_TYPE a[2] = {GERFS_VALUE(1.0, 0.0), GERFS_VALUE(0.0, 0.0)};
    int lda = 1;
    GERFS_COMPLEX_TYPE af[4] = {
        GERFS_VALUE(1.0, 0.0), GERFS_VALUE(0.0, 0.0),
        GERFS_VALUE(0.0, 0.0), GERFS_VALUE(1.0, 0.0)
    };
    int ldaf = 2;
    int ipiv[2] = {1, 2};
    GERFS_COMPLEX_TYPE b[2] = {GERFS_VALUE(1.0, 0.0), GERFS_VALUE(1.0, 0.0)};
    int ldb = 2;
    GERFS_COMPLEX_TYPE x[2] = {GERFS_VALUE(1.0, 0.0), GERFS_VALUE(1.0, 0.0)};
    int ldx = 2;
    GERFS_REAL_TYPE ferr[1] = {(GERFS_REAL_TYPE)0};
    GERFS_REAL_TYPE berr[1] = {(GERFS_REAL_TYPE)0};
    GERFS_COMPLEX_TYPE work[2] = {GERFS_VALUE(0.0, 0.0), GERFS_VALUE(0.0, 0.0)};
    GERFS_REAL_TYPE rwork[2] = {(GERFS_REAL_TYPE)0, (GERFS_REAL_TYPE)0};
    int info = 0;

    TEST_CASE(GERFS_LABEL ": rejects invalid lda");
    GERFS_CALL(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(-5, info, GERFS_LABEL " invalid lda info");
}

static void GERFS_TEST_QUICK_RETURN(void) {
    char trans = 'N';
    int n = 0;
    int nrhs = 1;
    GERFS_COMPLEX_TYPE a[1] = {GERFS_VALUE(0.0, 0.0)};
    int lda = 1;
    GERFS_COMPLEX_TYPE af[1] = {GERFS_VALUE(0.0, 0.0)};
    int ldaf = 1;
    int ipiv[1] = {0};
    GERFS_COMPLEX_TYPE b[1] = {GERFS_VALUE(0.0, 0.0)};
    int ldb = 1;
    GERFS_COMPLEX_TYPE x[1] = {GERFS_VALUE(0.0, 0.0)};
    int ldx = 1;
    GERFS_REAL_TYPE ferr[1] = {(GERFS_REAL_TYPE)1.25};
    GERFS_REAL_TYPE berr[1] = {(GERFS_REAL_TYPE)2.5};
    GERFS_COMPLEX_TYPE work[1] = {GERFS_VALUE(0.0, 0.0)};
    GERFS_REAL_TYPE rwork[1] = {(GERFS_REAL_TYPE)0};
    int info = -1;

    TEST_CASE(GERFS_LABEL ": quick return leaves estimates untouched");
    GERFS_CALL(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(0, info, GERFS_LABEL " n=0 info");
    GERFS_ASSERT_REAL_EQ(ferr[0], (GERFS_REAL_TYPE)1.25, (GERFS_REAL_TYPE)0.0);
    GERFS_ASSERT_REAL_EQ(berr[0], (GERFS_REAL_TYPE)2.5, (GERFS_REAL_TYPE)0.0);
}

static void GERFS_TEST_EXACT_RESIDUAL(void) {
    char trans = 'N';
    int n = 2;
    int nrhs = 1;
    GERFS_COMPLEX_TYPE a[4] = {
        GERFS_VALUE(2.0, 0.0), GERFS_VALUE(0.0, 0.0),
        GERFS_VALUE(0.0, 0.0), GERFS_VALUE(4.0, 0.0)
    };
    int lda = 2;
    GERFS_COMPLEX_TYPE af[4] = {
        GERFS_VALUE(2.0, 0.0), GERFS_VALUE(0.0, 0.0),
        GERFS_VALUE(0.0, 0.0), GERFS_VALUE(4.0, 0.0)
    };
    int ldaf = 2;
    int ipiv[2] = {1, 2};
    GERFS_COMPLEX_TYPE b[2] = {GERFS_VALUE(2.0, 0.0), GERFS_VALUE(4.0, 0.0)};
    int ldb = 2;
    GERFS_COMPLEX_TYPE x[2] = {GERFS_VALUE(1.0, 0.0), GERFS_VALUE(1.0, 0.0)};
    int ldx = 2;
    GERFS_REAL_TYPE ferr[1] = {(GERFS_REAL_TYPE)-1.0};
    GERFS_REAL_TYPE berr[1] = {(GERFS_REAL_TYPE)-1.0};
    GERFS_COMPLEX_TYPE work[2] = {GERFS_VALUE(0.0, 0.0), GERFS_VALUE(0.0, 0.0)};
    GERFS_REAL_TYPE rwork[2] = {(GERFS_REAL_TYPE)0, (GERFS_REAL_TYPE)0};
    int info = -1;

    TEST_CASE(GERFS_LABEL ": exact residual gives zero estimates");
    GERFS_CALL(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(0, info, GERFS_LABEL " exact solve info");
    GERFS_ASSERT_REAL_EQ(berr[0], (GERFS_REAL_TYPE)0.0, (GERFS_REAL_TYPE)1.0e-5);
    GERFS_ASSERT_REAL_EQ(ferr[0], (GERFS_REAL_TYPE)0.0, (GERFS_REAL_TYPE)1.0e-5);
}

static void GERFS_TEST_CONJ_TRANSPOSE_PATH(void) {
    char trans = 'C';
    int n = 2;
    int nrhs = 1;
    GERFS_COMPLEX_TYPE a[4] = {
        GERFS_VALUE(1.0, 1.0), GERFS_VALUE(0.0, 0.0),
        GERFS_VALUE(0.0, 0.0), GERFS_VALUE(2.0, -1.0)
    };
    int lda = 2;
    GERFS_COMPLEX_TYPE af[4] = {
        GERFS_VALUE(1.0, 1.0), GERFS_VALUE(0.0, 0.0),
        GERFS_VALUE(0.0, 0.0), GERFS_VALUE(2.0, -1.0)
    };
    int ldaf = 2;
    int ipiv[2] = {1, 2};
    GERFS_COMPLEX_TYPE b[2] = {GERFS_VALUE(1.0, -1.0), GERFS_VALUE(2.0, 1.0)};
    int ldb = 2;
    GERFS_COMPLEX_TYPE x[2] = {GERFS_VALUE(1.0, 0.0), GERFS_VALUE(1.0, 0.0)};
    int ldx = 2;
    GERFS_REAL_TYPE ferr[1] = {(GERFS_REAL_TYPE)-1.0};
    GERFS_REAL_TYPE berr[1] = {(GERFS_REAL_TYPE)-1.0};
    GERFS_COMPLEX_TYPE work[2] = {GERFS_VALUE(0.0, 0.0), GERFS_VALUE(0.0, 0.0)};
    GERFS_REAL_TYPE rwork[2] = {(GERFS_REAL_TYPE)0, (GERFS_REAL_TYPE)0};
    int info = -1;

    TEST_CASE(GERFS_LABEL ": conjugate-transpose path gives zero residual");
    GERFS_CALL(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(0, info, GERFS_LABEL " conjugate-transpose info");
    GERFS_ASSERT_REAL_EQ(berr[0], (GERFS_REAL_TYPE)0.0, (GERFS_REAL_TYPE)1.0e-5);
    GERFS_ASSERT_REAL_EQ(ferr[0], (GERFS_REAL_TYPE)0.0, (GERFS_REAL_TYPE)1.0e-5);
}

static void GERFS_TEST_INEXACT_SOLUTION(void) {
    char trans = 'N';
    int n = 2;
    int nrhs = 1;
    GERFS_COMPLEX_TYPE a[4] = {
        GERFS_VALUE(2.0, 0.0), GERFS_VALUE(0.0, 0.0),
        GERFS_VALUE(0.0, 0.0), GERFS_VALUE(4.0, 0.0)
    };
    int lda = 2;
    GERFS_COMPLEX_TYPE af[4] = {
        GERFS_VALUE(2.0, 0.0), GERFS_VALUE(0.0, 0.0),
        GERFS_VALUE(0.0, 0.0), GERFS_VALUE(4.0, 0.0)
    };
    int ldaf = 2;
    int ipiv[2] = {1, 2};
    GERFS_COMPLEX_TYPE b[2] = {GERFS_VALUE(2.0, 0.0), GERFS_VALUE(4.0, 0.0)};
    int ldb = 2;
    GERFS_COMPLEX_TYPE x[2] = {GERFS_VALUE(0.0, 0.0), GERFS_VALUE(0.0, 0.0)};
    int ldx = 2;
    GERFS_REAL_TYPE ferr[1] = {(GERFS_REAL_TYPE)-1.0};
    GERFS_REAL_TYPE berr[1] = {(GERFS_REAL_TYPE)-1.0};
    GERFS_COMPLEX_TYPE work[2] = {GERFS_VALUE(0.0, 0.0), GERFS_VALUE(0.0, 0.0)};
    GERFS_REAL_TYPE rwork[2] = {(GERFS_REAL_TYPE)0, (GERFS_REAL_TYPE)0};
    int info = -1;

    TEST_CASE(GERFS_LABEL ": inexact solution produces positive estimates");
    GERFS_CALL(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(0, info, GERFS_LABEL " inexact solve info");
    GERFS_ASSERT_REAL_EQ(berr[0], (GERFS_REAL_TYPE)1.0, (GERFS_REAL_TYPE)1.0e-5);
    GERFS_ASSERT_REAL_EQ(ferr[0], (GERFS_REAL_TYPE)1.0, (GERFS_REAL_TYPE)1.0e-5);
}

static void GERFS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(GERFS_LABEL " basic");
    GERFS_TEST_INVALID_TRANS();
    GERFS_TEST_NEGATIVE_N();
    GERFS_TEST_INVALID_LDA();
    GERFS_TEST_QUICK_RETURN();
    GERFS_TEST_EXACT_RESIDUAL();
    GERFS_TEST_CONJ_TRANSPOSE_PATH();
    GERFS_TEST_INEXACT_SOLUTION();
}
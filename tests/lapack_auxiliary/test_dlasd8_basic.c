/* Focused tests for dlasd8_ */
#include "../test_common.h"

#include <stdlib.h>
#include <string.h>

extern void dlasd8_(int *icompq, int *k, double *d, double *z, double *vf, double *vl, double *difl, double *difr,
                    int *lddifr, double *dsigma, double *work, int *info);

typedef struct {
    int icompq;
    int k;
    double d[4];
    double z[4];
    double vf[4];
    double vl[4];
    double difl[4];
    double difr[8];
    int lddifr;
    double dsigma[4];
    double work[16];
    int info;
} dlasd8_fixture_t;

static void init_dlasd8_fixture(dlasd8_fixture_t *fixture) {
    memset(fixture, 0, sizeof(*fixture));
    fixture->icompq = 0;
    fixture->k = 1;
    fixture->lddifr = 2;
    fixture->z[1] = -3.0;
}

static void call_dlasd8(dlasd8_fixture_t *fixture) {
    dlasd8_(&fixture->icompq, &fixture->k, &fixture->d[1], &fixture->z[1], &fixture->vf[1], &fixture->vl[1],
            &fixture->difl[1], &fixture->difr[3], &fixture->lddifr, &fixture->dsigma[1], &fixture->work[1],
            &fixture->info);
}

static void test_dlasd8_basic(void) {
    TEST_SUITE("dlasd8_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        dlasd8_fixture_t fixture;
        init_dlasd8_fixture(&fixture);
        fixture.icompq = -1;
        call_dlasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, -1, "dlasd8 invalid icompq");
    }

    TEST_CASE("Rejects K smaller than one");
    {
        dlasd8_fixture_t fixture;
        init_dlasd8_fixture(&fixture);
        fixture.k = 0;
        call_dlasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, -2, "dlasd8 invalid k");
    }

    TEST_CASE("Rejects LDDIFR smaller than K");
    {
        dlasd8_fixture_t fixture;
        init_dlasd8_fixture(&fixture);
        fixture.lddifr = 0;
        call_dlasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, -9, "dlasd8 invalid lddifr");
    }

    TEST_CASE("Quick return with K equals one stores the absolute singular value");
    {
        dlasd8_fixture_t fixture;
        init_dlasd8_fixture(&fixture);
        call_dlasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, 0, "dlasd8 quick return info");
        ASSERT_EQ_DBL(fixture.d[1], 3.0, 0.0, "dlasd8 quick return d[1]");
        ASSERT_EQ_DBL(fixture.difl[1], 3.0, 0.0, "dlasd8 quick return difl[1]");
    }

    TEST_CASE("ICOMPQ one initializes the auxiliary quick-return outputs");
    {
        dlasd8_fixture_t fixture;
        init_dlasd8_fixture(&fixture);
        fixture.icompq = 1;
        call_dlasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, 0, "dlasd8 quick return info with icompq");
        ASSERT_EQ_DBL(fixture.difl[2], 1.0, 0.0, "dlasd8 quick return difl[2]");
        ASSERT_EQ_DBL(fixture.difr[5], 1.0, 0.0, "dlasd8 quick return difr[2,1]");
    }
}

int main(void) {
    srand(42);
    test_dlasd8_basic();
    print_test_summary("dlasd8_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

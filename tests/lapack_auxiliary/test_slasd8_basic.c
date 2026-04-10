/* Focused tests for slasd8_ */
#include "../test_common.h"

#include <stdlib.h>
#include <string.h>

extern void slasd8_(int *icompq, int *k, float *d, float *z, float *vf, float *vl, float *difl, float *difr,
                    int *lddifr, float *dsigma, float *work, int *info);

typedef struct {
    int icompq;
    int k;
    float d[4];
    float z[4];
    float vf[4];
    float vl[4];
    float difl[4];
    float difr[8];
    int lddifr;
    float dsigma[4];
    float work[16];
    int info;
} slasd8_fixture_t;

static void init_slasd8_fixture(slasd8_fixture_t *fixture) {
    memset(fixture, 0, sizeof(*fixture));
    fixture->icompq = 0;
    fixture->k = 1;
    fixture->lddifr = 2;
    fixture->z[1] = -3.0F;
}

static void call_slasd8(slasd8_fixture_t *fixture) {
    slasd8_(&fixture->icompq, &fixture->k, &fixture->d[1], &fixture->z[1], &fixture->vf[1], &fixture->vl[1],
            &fixture->difl[1], &fixture->difr[3], &fixture->lddifr, &fixture->dsigma[1], &fixture->work[1],
            &fixture->info);
}

static void test_slasd8_basic(void) {
    TEST_SUITE("slasd8_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        slasd8_fixture_t fixture;
        init_slasd8_fixture(&fixture);
        fixture.icompq = -1;
        call_slasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, -1, "slasd8 invalid icompq");
    }

    TEST_CASE("Rejects K smaller than one");
    {
        slasd8_fixture_t fixture;
        init_slasd8_fixture(&fixture);
        fixture.k = 0;
        call_slasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, -2, "slasd8 invalid k");
    }

    TEST_CASE("Rejects LDDIFR smaller than K");
    {
        slasd8_fixture_t fixture;
        init_slasd8_fixture(&fixture);
        fixture.lddifr = 0;
        call_slasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, -9, "slasd8 invalid lddifr");
    }

    TEST_CASE("Quick return with K equals one stores the absolute singular value");
    {
        slasd8_fixture_t fixture;
        init_slasd8_fixture(&fixture);
        call_slasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, 0, "slasd8 quick return info");
        ASSERT_EQ_FLT(fixture.d[1], 3.0F, 0.0F, "slasd8 quick return d[1]");
        ASSERT_EQ_FLT(fixture.difl[1], 3.0F, 0.0F, "slasd8 quick return difl[1]");
    }

    TEST_CASE("ICOMPQ one initializes the auxiliary quick-return outputs");
    {
        slasd8_fixture_t fixture;
        init_slasd8_fixture(&fixture);
        fixture.icompq = 1;
        call_slasd8(&fixture);
        ASSERT_EQ_INT(fixture.info, 0, "slasd8 quick return info with icompq");
        ASSERT_EQ_FLT(fixture.difl[2], 1.0F, 0.0F, "slasd8 quick return difl[2]");
        ASSERT_EQ_FLT(fixture.difr[5], 1.0F, 0.0F, "slasd8 quick return difr[2,1]");
    }
}

int main(void) {
    srand(42);
    test_slasd8_basic();
    print_test_summary("slasd8_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

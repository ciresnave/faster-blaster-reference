/* Focused tests for slasd6_ */
#include "../test_common.h"

#include <stdlib.h>
#include <string.h>

extern void slasd6_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float *alpha, float *beta,
                    int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum,
                    float *poles, float *difl, float *difr, float *z, int *k, float *c, float *s, float *work,
                    int *iwork, int *info);

typedef struct {
    int icompq;
    int nl;
    int nr;
    int sqre;
    float d[4];
    float vf[4];
    float vl[4];
    float alpha;
    float beta;
    int idxq[4];
    int perm[4];
    int givptr;
    int givcol[20];
    int ldgcol;
    float givnum[20];
    int ldgnum;
    float poles[20];
    float difl[4];
    float difr[4];
    float z[4];
    int k;
    float c;
    float s;
    float work[32];
    int iwork[32];
    int info;
} slasd6_fixture_t;

static void init_slasd6_fixture(slasd6_fixture_t *fixture) {
    memset(fixture, 0, sizeof(*fixture));
    fixture->icompq = 0;
    fixture->nl = 1;
    fixture->nr = 1;
    fixture->sqre = 0;
    fixture->d[1] = 1.0F;
    fixture->d[2] = 2.0F;
    fixture->d[3] = 3.0F;
    fixture->vf[1] = 1.0F;
    fixture->vl[1] = 1.0F;
    fixture->alpha = 1.0F;
    fixture->beta = 0.5F;
    fixture->idxq[1] = 1;
    fixture->idxq[2] = 2;
    fixture->idxq[3] = 3;
    fixture->perm[1] = 1;
    fixture->perm[2] = 2;
    fixture->perm[3] = 3;
    fixture->ldgcol = 3;
    fixture->ldgnum = 3;
    fixture->info = 0;
}

static void call_slasd6(slasd6_fixture_t *fixture) {
    slasd6_(&fixture->icompq, &fixture->nl, &fixture->nr, &fixture->sqre, &fixture->d[1], &fixture->vf[1],
            &fixture->vl[1], &fixture->alpha, &fixture->beta, &fixture->idxq[1], &fixture->perm[1], &fixture->givptr,
            &fixture->givcol[4], &fixture->ldgcol, &fixture->givnum[4], &fixture->ldgnum, &fixture->poles[4],
            &fixture->difl[1], &fixture->difr[1], &fixture->z[1], &fixture->k, &fixture->c, &fixture->s,
            &fixture->work[1], &fixture->iwork[1], &fixture->info);
}

static void test_slasd6_basic(void) {
    TEST_SUITE("slasd6_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        slasd6_fixture_t fixture;
        init_slasd6_fixture(&fixture);
        fixture.icompq = -1;
        call_slasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -1, "slasd6 invalid icompq");
    }

    TEST_CASE("Rejects NL smaller than one");
    {
        slasd6_fixture_t fixture;
        init_slasd6_fixture(&fixture);
        fixture.nl = 0;
        call_slasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -2, "slasd6 invalid nl");
    }

    TEST_CASE("Rejects NR smaller than one");
    {
        slasd6_fixture_t fixture;
        init_slasd6_fixture(&fixture);
        fixture.nr = 0;
        call_slasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -3, "slasd6 invalid nr");
    }

    TEST_CASE("Rejects SQRE outside the supported range");
    {
        slasd6_fixture_t fixture;
        init_slasd6_fixture(&fixture);
        fixture.sqre = 2;
        call_slasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -4, "slasd6 invalid sqre");
    }

    TEST_CASE("Rejects LDGCOL smaller than N");
    {
        slasd6_fixture_t fixture;
        init_slasd6_fixture(&fixture);
        fixture.ldgcol = 2;
        call_slasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -14, "slasd6 invalid ldgcol");
    }

    TEST_CASE("Rejects LDGNUM smaller than N");
    {
        slasd6_fixture_t fixture;
        init_slasd6_fixture(&fixture);
        fixture.ldgnum = 2;
        call_slasd6(&fixture);
        ASSERT_EQ_INT(fixture.info, -16, "slasd6 invalid ldgnum");
    }
}

int main(void) {
    srand(42);
    test_slasd6_basic();
    print_test_summary("slasd6_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

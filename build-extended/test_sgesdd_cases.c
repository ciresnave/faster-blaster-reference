#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

extern int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u,
               int ldu, float *vt, int ldvt,
               float *work, int lwork, int *iwork, int *info);

// Mirror of corpus LCG
typedef struct { unsigned int s; } lcg_t;
static void lcg_seed_r(lcg_t *r, unsigned int s) { r->s = s; }
static double lcg_normal_r(lcg_t *r) {
    r->s = r->s * 1664525u + 1013904223u;
    unsigned int a = r->s;
    r->s = r->s * 1664525u + 1013904223u;
    unsigned int b = r->s;
    float u1 = (float)(a >> 8) / (float)(1 << 24);
    float u2 = (float)(b >> 8) / (float)(1 << 24);
    if (u1 < 1e-6f) u1 = 1e-6f;
    return sqrtf(-2.0f * logf(u1)) * cosf(2.0f * 3.14159265f * u2);
}

static void fill(float *dest, int n, double magnitude, lcg_t *rng) {
    for (int i = 0; i < n; i++)
        dest[i] = (float)(lcg_normal_r(rng) * magnitude);
}

int test_sgesdd_case(const char *name, double magnitude, unsigned int seed) {
    int m = 128, n = 128, minmn = 128;
    float *A = (float*)malloc(m*n*sizeof(float));
    float *s = (float*)malloc(minmn*sizeof(float));
    float *U = (float*)malloc(m*minmn*sizeof(float));
    float *VT = (float*)malloc(minmn*n*sizeof(float));
    int lwork = 3*minmn*minmn + 7*minmn;
    float *work = (float*)malloc(lwork*sizeof(float));
    int *iwork = (int*)malloc(8*minmn*sizeof(int));
    
    lcg_t rng; lcg_seed_r(&rng, seed);
    fill(A, m*n, magnitude, &rng);
    // snapshot
    float alpha = (float)(lcg_normal_r(&rng) * magnitude);
    float beta  = (float)(lcg_normal_r(&rng) * magnitude);
    
    int info = 0;
    int r = sgesdd_ref('A', m, n, A, n, s, U, m, VT, minmn, work, lwork, iwork, &info);
    printf("  %-30s: r=%d info=%d s[0]=%.4g\n", name, r, info, s[0]);
    
    free(A); free(s); free(U); free(VT); free(work); free(iwork);
    return r;
}

int main(void) {
    unsigned int op_id = 321; // SGESDD
    unsigned int dtype = 0;   // F32
    unsigned int sc = 0;      // SMALL
    
    printf("=== sgesdd corpus cases ===\n");
    // 8 standard cases
    for (int ci = 0; ci < 8; ci++) {
        unsigned int seed = (op_id * 2654435761u) ^ (dtype * 40503u) ^ (sc * 7u) ^ ((unsigned int)ci * 1234567u);
        char name[40]; sprintf(name, "standard case %d", ci);
        test_sgesdd_case(name, 1.0, seed);
    }
    // underflow
    {
        unsigned int seed = (op_id * 2654435761u) ^ (dtype * 40503u) ^ (sc * 13u) ^ 0xDEADu;
        test_sgesdd_case("extreme underflow 1e-30", 1e-30, seed);
    }
    // overflow
    {
        unsigned int seed = (op_id * 2654435761u) ^ (dtype * 40503u) ^ (sc * 17u) ^ 0xCAFEu;
        test_sgesdd_case("extreme overflow 1e+14", 1e+14, seed);
    }
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

extern int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u,
               int ldu, float *vt, int ldvt,
               float *work, int lwork, int *iwork, int *info);

extern int ssygv_ref(int itype, char jobz, char uplo, int n, float *a, int lda, float *b,
              int ldb, float *w, float *work, int lwork, int *info);

// LCG RNG same as corpus
static unsigned int lcg_state = 0;
static void lcg_seed(unsigned int s) { lcg_state = s; }
static float lcg_normal(void) {
    // Box-Muller
    lcg_state = lcg_state * 1664525u + 1013904223u;
    float u1 = (float)(lcg_state >> 16) / 65536.0f + 1e-10f;
    lcg_state = lcg_state * 1664525u + 1013904223u;
    float u2 = (float)(lcg_state >> 16) / 65536.0f + 1e-10f;
    return sqrtf(-2.0f * logf(u1)) * cosf(2.0f * 3.14159265f * u2);
}

int main(void) {
    int m = 4, n = 4;  // Small test first
    float A[16], B[16], s[4], U[16], VT[16], w[4], work[200];
    int info, iwork[32];
    
    // Fill with random data
    for (int i = 0; i < 16; i++) A[i] = (float)(i+1) * 0.1f * (i%3==0 ? -1 : 1);
    
    printf("=== sgesdd 4x4 test ===\n");
    printf("lda=%d n=%d check: lda<n? %d\n", n, n, n < n);
    info = 0;
    int r = sgesdd_ref('A', m, n, A, n, s, U, m, VT, n, work, 200, iwork, &info);
    printf("info=%d r=%d s=[%.4f %.4f %.4f %.4f]\n", info, r, s[0],s[1],s[2],s[3]);
    
    // Test ssygv with identity B (should work)
    printf("\n=== ssygv 4x4 with identity B ===\n");
    float A2[16] = {4, 2, 1, 0, 2, 5, 3, 1, 1, 3, 6, 2, 0, 1, 2, 7};
    // identity B
    float BI[16] = {1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1};
    int r2 = ssygv_ref(1, 'V', 'U', 4, A2, 4, BI, 4, w, work, 200, &info);
    printf("info=%d r=%d w=[%.4f %.4f %.4f %.4f]\n", info, r2, w[0],w[1],w[2],w[3]);
    
    // Test ssygv with random B (non-SPD - corpus case)
    printf("\n=== ssygv 4x4 with random B (non-SPD) ===\n");
    float A3[16] = {4, 2, 1, 0, 2, 5, 3, 1, 1, 3, 6, 2, 0, 1, 2, 7};
    float BR[16] = {0.1f,-0.5f,0.3f,-0.2f, -0.5f,0.8f,0.1f,0.4f, 0.3f,0.1f,-0.2f,0.7f, -0.2f,0.4f,0.7f,0.3f};
    int r3 = ssygv_ref(1, 'V', 'U', 4, A3, 4, BR, 4, w, work, 200, &info);
    printf("info=%d r=%d (non-zero=oracle_fatal)\n", info, r3);
    
    return 0;
}

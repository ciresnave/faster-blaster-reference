#include <stdio.h>
#include <stdlib.h>
#include <string.h>

extern int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u,
               int ldu, float *vt, int ldvt,
               float *work, int lwork, int *iwork, int *info);

static unsigned int g_rng = 12345;
static float next_float(void) {
    g_rng = g_rng * 1664525u + 1013904223u;
    return ((float)(int)(g_rng >> 14) / (float)(1 << 17));
}

int main(void) {
    int m = 128, n = 128;
    int minmn = 128;
    
    float *A = (float*)malloc(m*n*sizeof(float));
    float *s = (float*)malloc(minmn*sizeof(float));
    float *U = (float*)malloc(m*minmn*sizeof(float));
    float *VT = (float*)malloc(minmn*n*sizeof(float));
    int lwork = 3*minmn*minmn + 7*minmn;
    float *work = (float*)malloc(lwork*sizeof(float));
    int *iwork = (int*)malloc(8*minmn*sizeof(int));
    
    // corpus seed for op_id=321 (SGESDD), dtype=F32=0, size_class=SMALL=0, case=0
    unsigned int seed = (321u * 2654435761u) ^ (0u * 40503u) ^ (0u * 7u) ^ (0u * 1234567u);
    printf("Corpus seed for case 0: %u\n", seed);
    // Fill A with normal distribution data (magnitude 1.0)
    g_rng = seed;
    for (int i = 0; i < m*n; i++) A[i] = next_float();
    
    int info = 0;
    printf("Calling sgesdd_ref 128x128...\n");
    int r = sgesdd_ref('A', m, n, A, n, s, U, m, VT, minmn, work, lwork, iwork, &info);
    printf("r=%d info=%d s[0]=%.4f s[1]=%.4f s[127]=%.4f\n", r, info, s[0], s[1], s[127]);
    
    free(A); free(s); free(U); free(VT); free(work); free(iwork);
    return 0;
}

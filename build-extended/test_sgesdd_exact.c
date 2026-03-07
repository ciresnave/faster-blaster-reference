#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

extern int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u,
               int ldu, float *vt, int ldvt,
               float *work, int lwork, int *iwork, int *info);

typedef struct { unsigned int s; } lcg_t;
static void lcg_seed_r(lcg_t *r, unsigned int s) { r->s = s; }
static double lcg_next(lcg_t *r) {
    r->s = r->s * 1664525u + 1013904223u;
    return (double)(int)r->s / (double)(1u<<31);
}
static double lcg_normal_r(lcg_t *r) {
    double u1 = (lcg_next(r) + 1.0) / 2.0 + 1e-10;
    double u2 = (lcg_next(r) + 1.0) / 2.0;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * 3.14159265358979323846 * u2);
}

// Mirror of judge's fill_typed
static void fill_typed(float *dest, int n, double mean, double std, lcg_t *rng) {
    for (int i = 0; i < n; i++)
        dest[i] = (float)(lcg_normal_r(rng) * std + mean);
}

int main(void) {
    int m = 128, n = 128, minmn = 128;
    unsigned int op_id = 321, dtype = 0, sc = 0;
    int ci = 0;
    unsigned int seed = (op_id * 2654435761u) ^ (dtype * 40503u) ^ (sc * 7u) ^ ((unsigned int)ci * 1234567u);
    
    int a_elts = m * n; // k=128, k*n = 128*128 = 16384? No...
    // From corpus: lda = k = 128, A = m*k... wait, for LAPACK ops lda = k = 128
    // But sgesdd A is m x n, lda = n = 128. Corpus lda = k = 128 so that's ok.
    int lda = 128;
    int ldb_corpus = 128; // corpus b_elts = k*n = 128*128
    int c_elts = m * n;
    
    // Corpus fills A (a_elts = m*k = 128*128 = 16384? or m*n?)
    // From init_case_buffers: a_elts = (k>0) ? m*k : ... for k=128 → a_elts = m*k = 16384
    // But corpus fills with a_elts elements, and sgesdd reads A as m x n with lda=n
    // m=128, n=128, k=128, so a_elts = 128*128 = 16384, lda = k = 128
    // For sgesdd: A is m x n matrix, lda = n = 128 → they match!
    
    lcg_t rng; lcg_seed_r(&rng, seed);
    float *A = (float*)malloc(a_elts * sizeof(float));
    float *B = (float*)malloc(ldb_corpus * n * sizeof(float));  // corpus B
    float *C = (float*)malloc(c_elts * sizeof(float));
    
    fill_typed(A, a_elts, 0.0, 1.0, &rng);
    fill_typed(B, ldb_corpus*n, 0.0, 1.0, &rng);
    fill_typed(C, c_elts, 0.0, 1.0, &rng);
    double alpha = lcg_normal_r(&rng);
    double beta  = lcg_normal_r(&rng);
    
    printf("Corpus case 0 A[0]=%f A[1]=%f alpha=%f\n", A[0], A[1], alpha);
    
    // Now exactly what run_sgesdd does:
    float *A_oracle = (float*)malloc(lda * n * sizeof(float));
    float *s_oracle = (float*)malloc(minmn * sizeof(float));
    float *U = (float*)malloc(m * minmn * sizeof(float));
    float *VT = (float*)malloc(minmn * n * sizeof(float));
    
    printf("A_oracle=%p s_oracle=%p U=%p VT=%p\n", (void*)A_oracle, (void*)s_oracle, (void*)U, (void*)VT);
    
    memcpy(A_oracle, A, lda*n*sizeof(float));
    
    // The judge calls: oracle->sgesdd(layout=0, jobz='A', m=128, n=128, A_oracle, lda=128, s_oracle, U, m=128, VT, minmn=128)
    // ref_sgesdd calls sgesdd_ref('A', 128, 128, A, 128, s, U, 128, VT, 128, work, lwork, iwork, &info)
    
    int lwork = 3*minmn*minmn + 7*minmn;
    float *work = (float*)malloc(lwork*sizeof(float));
    int *iwork = (int*)malloc(8*minmn*sizeof(int));
    int info = 0;
    int r = sgesdd_ref('A', m, n, A_oracle, lda, s_oracle, U, m, VT, minmn, work, lwork, iwork, &info);
    printf("r=%d info=%d s[0]=%f\n", r, info, s_oracle[0]);
    
    free(A); free(B); free(C); free(A_oracle); free(s_oracle); free(U); free(VT); free(work); free(iwork);
    return 0;
}

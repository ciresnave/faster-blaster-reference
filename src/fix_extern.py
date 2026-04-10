import sys

def main():
    test_file = "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/tests/test_lapack_drivers.c"
    with open(test_file, "r") as f:
        content = f.read()

    # Fix the extern declaration for sggsvd_
    old_extern = "extern void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq, float *work, int *lwork, int *iwork, int *info);"
    new_extern = "extern void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq, float *work, int *iwork, int *info);"
    
    content = content.replace(old_extern, new_extern)
    
    with open(test_file, "w") as f:
        f.write(content)
        
    print("Fixed extern sggsvd_")

if __name__ == "__main__":
    main()

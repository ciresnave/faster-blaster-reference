/* CUNGRQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cungrq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cungrq: no-underscore C alias for Fortran-convention cungrq_ */
void cungrq(int *info) {
    cungrq_(info);
}

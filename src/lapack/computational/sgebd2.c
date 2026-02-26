/* SGEBD2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sgebd2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgebd2: no-underscore C alias for Fortran-convention sgebd2_ */
void sgebd2(int *info) {
    sgebd2_(info);
}

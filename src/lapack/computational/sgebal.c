/* SGEBAL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sgebal_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgebal: no-underscore C alias for Fortran-convention sgebal_ */
void sgebal(int *info) {
    sgebal_(info);
}

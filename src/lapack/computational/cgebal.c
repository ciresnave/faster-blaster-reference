/* CGEBAL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgebal_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgebal: no-underscore C alias for Fortran-convention cgebal_ */
void cgebal(int *info) {
    cgebal_(info);
}

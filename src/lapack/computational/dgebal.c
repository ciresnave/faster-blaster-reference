/* DGEBAL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dgebal_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgebal: no-underscore C alias for Fortran-convention dgebal_ */
void dgebal(int *info) {
    dgebal_(info);
}

/* ZGEBAL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgebal_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgebal: no-underscore C alias for Fortran-convention zgebal_ */
void zgebal(int *info) {
    zgebal_(info);
}

#include "utils.h"
#include <stdio.h>

void free_matrix(Matrix *mtx) {
    if (!mtx)
        return;
    if (mtx->IA)
        free(mtx->IA);
    if (mtx->JA)
        free(mtx->JA);
    if (mtx->A)
        free(mtx->A);
    free(mtx);
}

size_t checksum_matrix(Matrix *mtx) {
    size_t sum = 0;
    sum += mtx->n;
    for (size_t i = 0; i < mtx->n + 1; ++i)
        sum += mtx->IA[i];
    for (size_t i = 0; i < mtx->IA[mtx->n]; ++i)
        sum += mtx->JA[i];
    return sum;
}

void print_matrix(Matrix *mtx, int verbose) {
    printf("** Sparse matrix of size %zu with %zu non-zero elems <cs 0x%lX> **\n", mtx->n, mtx->IA[mtx->n], checksum_matrix(mtx));
    if (!verbose)
        return;

    printf("IA = [");
    for (size_t i = 0; i < mtx->n + 1; ++i) {
        if (i)
            printf(", ");
        printf(" %zu", mtx->IA[i]);
    }
    printf("]\nJA = [");
    for (size_t i = 0; i < mtx->IA[mtx->n]; ++i) {
        if (i)
            printf(", ");
        printf(" %zu", mtx->JA[i]);
    }
    printf("]\n");

    if (mtx->A) {
        printf("]\nA = [");
        for (size_t i = 0; i < mtx->IA[mtx->n]; ++i) {
            if (i)
                printf(", ");
            printf(" %lf", mtx->A[i]);
        }
        printf("]\n");
    }
}

void free_res(SLAEResult *res) {
    if (!res)
        return;
    if (res->x)
        free(res->x);
    free(res);
}

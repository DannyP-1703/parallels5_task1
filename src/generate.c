#include "generate.h"

static size_t translate_coords(size_t i, size_t j, size_t nx) {
    return j + i * nx;
}

static int is_corner(size_t i, size_t j, size_t rows, size_t cols) {
    return (i == 0 && j == 0) || (i == rows - 1 && j == cols - 1) ||
           (i == 0 && j == cols - 1) || (i == rows - 1 && j == 0);
}

static int is_edge(size_t i, size_t j, size_t rows, size_t cols) {
    return i == 0 || j == 0 || i == rows - 1 || j == cols - 1;
}

static int is_cell_divided(size_t number, size_t k1, size_t k2) {
    return k1 <= number % (k1 + k2);
}

Matrix *generate(size_t nx, size_t ny, size_t k1, size_t k2) {
    // grid params
    size_t cols = nx + 1;
    size_t rows = ny + 1;
    size_t N = cols * rows;

    // degree of each node
    size_t *deg = (size_t *)calloc(N, sizeof(*deg));
    if (!deg)
        return NULL;

    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            size_t p = translate_coords(i, j, cols);
            deg[p] = 1;

            if (is_corner(i, j, rows, cols)) {
                deg[p] += 2;
            } else if (is_edge(i, j, rows, cols)) {
                deg[p] += 3;
            } else {
                deg[p] += 4;
            }

            // get upper-right adjacent cell to see if it's divided
            if (j < cols - 1 && i > 0) {
                size_t ur_cell = translate_coords(i - 1, j, nx);
                deg[p] += is_cell_divided(ur_cell, k1, k2);
            }

            // get lower-left adjacent cell to see if it's divided
            if (i < rows - 1 && j > 0) {
                size_t ll_cell = translate_coords(i, j - 1, nx);
                deg[p] += is_cell_divided(ll_cell, k1, k2);
            }
        }
    }

    // build IA
    size_t *IA = (size_t *)malloc((N + 1) * sizeof(size_t));
    if (!IA) {
        free(deg);
        return NULL;
    }

    size_t total = 0;
    IA[0] = 0;
    for (size_t i = 0; i < N; ++i) {
        IA[i + 1] = total += deg[i];
    }

    free(deg);

    // build JA
    size_t *JA = (size_t *)malloc(total * sizeof(size_t));
    if (!JA) {
        free(IA);
        return NULL;
    }

    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            size_t p = translate_coords(i, j, cols);
            size_t indx = IA[p];

            if (i != 0) {
                JA[indx++] = translate_coords(i - 1, j, cols);
            }

            // get upper-right adjacent cell to see if it's divided
            if (j < cols - 1 && i > 0) {
                if (is_cell_divided(translate_coords(i - 1, j, nx), k1, k2)) {
                    JA[indx++] = translate_coords(i - 1, j + 1, cols);
                }
            }

            if (j != 0) {
                JA[indx++] = translate_coords(i, j - 1, cols);
            }

            JA[indx++] = p;

            if (j < cols - 1) {
                JA[indx++] = translate_coords(i, j + 1, cols);
            }

            // get lower-left adjacent cell to see if it's divided
            if (i < rows - 1 && j > 0) {
                if (is_cell_divided(translate_coords(i, j - 1, nx), k1, k2)) {
                    JA[indx++] = translate_coords(i + 1, j - 1, cols);
                }
            }

            if (i < rows - 1) {
                JA[indx++] = translate_coords(i + 1, j, cols);
            }
        }
    }

    Matrix *mtx = (Matrix *)malloc(sizeof(Matrix));
    if (!mtx) {
        free(IA);
        free(JA);
        return NULL;
    }

    mtx->n = N;
    mtx->IA = IA;
    mtx->JA = JA;
    return mtx;
}

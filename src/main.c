#include <errno.h>
#include <limits.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

#include "generate.h"
#include "fill.h"
#include "solve.h"


static int parse_size_t(const char *s, size_t *out) {
    char *end = NULL;
    errno = 0;
    unsigned long long val = strtoull(s, &end, 10);
    if (end == s) {
        fprintf(stderr, "invalid number: '%s'\n", s);
        return 0;
    }
    if (*end != '\0') {
        fprintf(stderr, "trailing characters after number: '%s'\n", s);
        return 0;
    }
    if (errno == ERANGE) {
        fprintf(stderr, "value out of range: '%s'\n", s);
        return 0;
    }
    if (val > (unsigned long long)ULONG_MAX) {
        fprintf(stderr, "value too large for size_t: '%s'\n", s);
        return 0;
    }
    *out = (size_t)val;
    return 1;
}

int main(int argc, char *argv[]) {
    if (argc == 1) {
        printf("Usage: %s nx ny k1 k2\n", argv[0]);
        printf("  nx, ny, k1, k2  -- unsigned integers (cells in x/y and pattern parameters)\n");
        return 0;
    }

    if (argc != 5) {
        fprintf(stderr, "Error: expected 4 arguments, got %d\n", argc - 1);
        fprintf(stderr, "Usage: %s nx ny k1 k2\n", argv[0]);
        return 1;
    }

    size_t nx = 0, ny = 0, k1 = 0, k2 = 0;
    if (!parse_size_t(argv[1], &nx))
        return 1;
    if (!parse_size_t(argv[2], &ny))
        return 1;
    if (!parse_size_t(argv[3], &k1))
        return 1;
    if (!parse_size_t(argv[4], &k2))
        return 1;

    Matrix *mtx = generate(nx, ny, k1, k2);
    double *b = fill(mtx);
    
    print_matrix(mtx, 0);

    SLAEResult *res = solve(mtx, b, 0.0001, 500);


    // free_matrix(mtx);
    free(b);
    free_res(res);

    return 0;
}

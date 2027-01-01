#include <assert.h>
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include "tables.h"
#include "vecMat.h"

/* Helper: checks A * x == b for m x m matrix A (stride jumpA) */
static int verify_solution(const galField *g, size_t m,
                           const uint8_t *A, size_t jumpA,
                           const uint8_t *x, const uint8_t *b) {
    for (size_t r = 0; r < m; r++) {
        uint8_t acc = 0u;
        const uint8_t *rp = A + r * jumpA;
        for (size_t c = 0; c < m; c++) {
            acc = gfAdd(acc, gfTabMul(g, rp[c], x[c]));
        }
        if (acc != b[r]) return 0;
    }
    return 1;
}

int main(void) {
    galField gf16;
    assert(initTab(&gf16, 4u, 0x13u) == 0);

    /* 1. Invertible 3x3 system + strided jump = 8 (cols 0..3 = A, col 3 = b) */
    const size_t m = 3u;
    const size_t jump = 8u;
    uint8_t orig_A[3][3] = {
        { 0x2, 0x5, 0x1 },
        { 0x7, 0x3, 0x4 },
        { 0x1, 0x9, 0x6 }
    };
    uint8_t orig_b[3] = { 0xb, 0x2, 0xd };

    uint8_t aug_buf[3 * 8];
    memset(aug_buf, 0xaa, sizeof(aug_buf)); /* poison padding to catch stride bugs */
    for (size_t r = 0; r < m; r++) {
        for (size_t c = 0; c < m; c++) aug_buf[r * jump + c] = orig_A[r][c];
        aug_buf[r * jump + m] = orig_b[r];
    }

    uint8_t x_buf[3] = {0};
    galFieldMat aug = { .row = m, .col = m + 1u, .jump = jump, .elem = aug_buf };
    galFieldVec x   = { .len = m, .elem = x_buf };

    int rc = gaussSolve(&gf16, &aug, &x);
    assert(rc == 0);
    assert(verify_solution(&gf16, m, &orig_A[0][0], 3u, x_buf, orig_b));

    /* 2. Singular system (row 2 = row 0 + row 1 in GF(16) via XOR) */
    uint8_t sing_buf[3 * 4] = {
        0x2, 0x5, 0x1, 0xb,
        0x7, 0x3, 0x4, 0x2,
        0x2 ^ 0x7, 0x5 ^ 0x3, 0x1 ^ 0x4, 0xb ^ 0x2
    };
    galFieldMat sing = { .row = 3u, .col = 4u, .jump = 4u, .elem = sing_buf };
    rc = gaussSolve(&gf16, &sing, &x);
    assert(rc == 1);

    /* 3. Zero-pivot-at-row-0 requiring row swap */
    uint8_t swap_buf[2 * 3] = {
        0x0, 0x3, 0x6,
        0x5, 0x2, 0x9
    };
    galFieldMat swap_m = { .row = 2u, .col = 3u, .jump = 3u, .elem = swap_buf };
    uint8_t x2_buf[2] = {0};
    galFieldVec x2 = { .len = 2u, .elem = x2_buf };
    rc = gaussSolve(&gf16, &swap_m, &x2);
    assert(rc == 0);
    assert(verify_solution(&gf16, 2u, (const uint8_t[]){0x0, 0x3, 0x5, 0x2}, 2u,
                           x2_buf, (const uint8_t[]){0x6, 0x9}));

    printf("PASS: gaussSolve (strided, singular, swap)\n");
    return 0;
}

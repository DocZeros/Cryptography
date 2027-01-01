#include <stdio.h>
#include <stddef.h>
#include <stdint.h>
#include "tables.h"
#include "vecMat.h"

// not using the 2 dim array in c, because i need custom addition and mult
// for mat nav: elem[(row*jump) + col]

//use upper triangular mat for storing quadratic forms
// general nxn matrices use up too much memory for storing quadratics
// useful when operating with more real cases of uov


//storing in the 1st operand, kinda like assembly
void vecAdd (galFieldVec *a, galFieldVec *b){
    for (int i = 0; i < a->len; i++){
        a->elem[i] = gfAdd(a->elem[i], b->elem[i]);
    }
}

void vecScale (galField *g, galFieldVec *a, uint8_t val){
    for (int i = 0; i < a->len; i++){
        a->elem[i] = gfTabMul(g, a->elem[i], val);
    }
}

//mat * vec
void matVecMul (galField *g, galFieldMat *m, galFieldVec *v, galFieldVec *final){
    size_t rows = m->row;
    size_t cols = m->col;
    for (size_t r = 0; r < rows; r++){
        uint8_t acc = 0u;
        uint8_t *rp = m->elem + (r*m->jump);
        for (size_t c = 0; c < cols; c++){
            uint8_t p = gfTabMul(g, rp[c], v->elem[c]);
            acc = gfAdd(acc, p);
        }
        final->elem[r] = acc;
    }
}

//mat transposition
void matTrans (galFieldMat *x, galFieldMat *y){
    for (size_t r = 0; r < x->row; r++){
        uint8_t *rp = x->elem + (r * x->jump);
        for (size_t c = 0; c < x->col; c++){
            y->elem[(c * y->jump) + r] = rp[c];
        }
    }
}

void matMult (galField *g, galFieldMat *a, galFieldMat *b, galFieldMat *final) {
    // (kinda) callocing the final mat
    for (size_t r = 0; r < final->row; r++){
        uint8_t *cp = final->elem + (r * final->jump);
        for (size_t c = 0; c < final->col; c++){
            cp[c] = 0u;
        }
    }

    for (size_t i = 0; i < a->row; i++){
        uint8_t *aRowptr = a->elem + (i * a->jump);
        uint8_t *finalp = final->elem + (i * final->jump);
        for (size_t k = 0; k < a->col; k++){
            uint8_t aik = aRowptr[k];
            // i can account for 0, but it would look through the table for no reason.
            // extra computation :(
            if (aik == 0u){
                continue;
            }
            uint8_t *bRowptr = b->elem + (k * b->jump);
            for (size_t j = 0; j < b->col; j++){
                finalp[j] = gfAdd(finalp[j], gfTabMul(g, aik, bRowptr[j]));
            }
            //for element of a, it is aik
            //for element of b, it is bkj
            //for element of final, it is fij 
        } 
    }
}

//utri operations
//utri navigation fn
size_t utriOff (size_t n, size_t i, size_t j){
    if (i > j){
        size_t tmp = i;
        i = j;
        j = tmp;
    }
    return ((i*n) - (i*(i-1u))/2u + (j-i));
}

//i don't want to write these again and again, so just defining fns
uint8_t utriGet (galFieldUtri *a, size_t i, size_t j){
    return a->elem[utriOff(a->n, i, j)];
}

void utriSet (galFieldUtri *a, size_t i, size_t j, uint8_t val) {
    a->elem[utriOff(a->n, i, j)] = val;
}

// x^T*Q*x over GF(2^m)
uint8_t utriEval (galField *g, galFieldUtri *q, galFieldVec *x){
    uint8_t acc = 0u;
    size_t n = q->n;
    for (size_t i = 0; i < n; i++){
        uint8_t xi = x->elem[i];

        //diagonal terms
        uint8_t diag = gfTabMul(g, utriGet(q, i, i), gfTabMul(g, xi, xi));
        acc = gfAdd(acc, diag);

        //off diag terms
        for (size_t j = i + 1u; j < n; j++){
            uint8_t xj = x->elem[j];
            uint8_t term = gfTabMul(g, utriGet(q, i, j), gfTabMul(g, xi, xj));
            acc = gfAdd(acc, term);
        }
    }
    return acc;
}

// now the solving engine
// this is polynomial time, i can optimise here 
int gaussSolve (galField *g, galFieldMat *augMat, galFieldVec *x){
    size_t m =augMat->row;
    for (size_t col = 0; col < m; col++){
        size_t piv = col;
        // we need to look for a row with a non zero entry in the pivot column for now
        while (piv < m && augMat->elem[(piv * augMat->jump) + col] == 0u){
            piv++;
        }
        if (piv == m){
            return 1;
            //since it is a singular system, we need new vinegar
        }

        if (piv != col){
            uint8_t *rCol = augMat->elem + (col * augMat->jump);
            uint8_t *rPiv = augMat->elem + (piv * augMat->jump);

            //if yes then swap the row into column
            for (size_t j = col; j <= m; j++){
                uint8_t tmp = rCol[j];
                rCol[j] = rPiv[j];
                rPiv[j] = tmp;
            }
        }

        //norm the rows so the pivoted entry becomes 1 now
        uint8_t *pivRow = augMat->elem + (col * augMat->jump);
        uint8_t invPiv = g->inv[pivRow[col]];
        for (size_t j = col; j <= m; j++){
            pivRow[j] = gfTabMul(g, pivRow[j], invPiv);
        }

        //eliminate in other rows 
        // GAUSS JORDAN!!!
        for (size_t r = 0; r < m; r++){
            if (r == col){
                continue;
            }
            uint8_t *rowp = augMat->elem + (r*augMat->jump);
            uint8_t fac = rowp[col];
            if (fac == 0u){
                continue;
            }
            for (size_t j = col; j <= m; j++){
                uint8_t p = gfTabMul(g, fac, pivRow[j]);
                rowp[j] = gfAdd(rowp[j], p);
            }
        }
    }

    for (size_t i = 0; i < m; i++){
        x->elem[i] = augMat->elem[(i* augMat->jump) + m];
    }
    return 0;
}
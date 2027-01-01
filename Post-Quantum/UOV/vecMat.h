#ifndef VECMAT_H
#define VECMAT_H

#include <stdio.h>
#include <stddef.h>
#include <stdint.h>
#include "tables.h"

typedef struct {
    size_t len;
    uint8_t *elem;
}galFieldVec;

typedef struct {
    size_t row;
    size_t col;
    size_t jump;
    uint8_t *elem;
}galFieldMat;

typedef struct {
    size_t n;
    uint8_t *elem;
}galFieldUtri;

void vecAdd (galFieldVec *a, galFieldVec *b);
void vecScale (galField *g, galFieldVec *a, uint8_t val);
void matVecMul (galField *g, galFieldMat *m, galFieldVec *v, galFieldVec *final);
void matTrans (galFieldMat *x, galFieldMat *y);
void matMult (galField *g, galFieldMat *a, galFieldMat *b, galFieldMat *final);
size_t utriOff (size_t n, size_t i, size_t j);
uint8_t utriGet (galFieldUtri *a, size_t i, size_t j);
void utriSet (galFieldUtri *a, size_t i, size_t j, uint8_t val);
uint8_t utriEval (galField *g, galFieldUtri *q, galFieldVec *x);
int gaussSolve (galField *g, galFieldMat *augMat, galFieldVec *x);

#endif

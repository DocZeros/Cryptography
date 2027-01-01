#ifndef TABLES_H
#define TABLES_H

#include <stddef.h>
#include <stdint.h>

#define MAXORDER 256u
#define EXPTABLE 512u

typedef struct {
    uint16_t ord;
    uint32_t poly;
    uint8_t  m;
    uint8_t  gen;
    uint8_t  expTable[EXPTABLE];
    uint16_t logTable[MAXORDER];
    uint8_t  inv[MAXORDER];
} galField; 

uint8_t  gfAdd(uint8_t a, uint8_t b);
uint8_t  gfSubs(uint8_t a, uint8_t b);
uint32_t polyReduc(uint32_t acc, uint8_t m, uint32_t poly);
uint8_t  mul(uint8_t a, uint8_t b, uint8_t m, uint32_t poly);
uint8_t  powMul(uint8_t a, uint32_t exp, uint8_t m, uint32_t poly);
int      initTab(galField *g, uint8_t m, uint32_t poly);
uint8_t  gfTabMul(galField *g, uint8_t a, uint8_t b);

#endif

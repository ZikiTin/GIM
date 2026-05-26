#ifndef HEAP_H
#define HEAP_H

#include "promotion.h"

typedef struct {
    PromotionCandidate *data;
    int size;
    int capacity;
} PromotionHeap;

int heap_init(PromotionHeap *heap, int initial_capacity);
void heap_free(PromotionHeap *heap);

int heap_is_empty(const PromotionHeap *heap);
int heap_push(PromotionHeap *heap, PromotionCandidate item);
int heap_pop(PromotionHeap *heap, PromotionCandidate *out_top);
int heap_peek(const PromotionHeap *heap, PromotionCandidate *out_top);

#endif
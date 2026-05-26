#include "heap.h"
#include <stdlib.h>

static int better(const PromotionCandidate *a, const PromotionCandidate *b) {
    if (a->lambda > b->lambda) return 1;
    if (a->lambda < b->lambda) return 0;

    if (a->score > b->score) return 1;
    if (a->score < b->score) return 0;

    if (a->radius < b->radius) return 1;
    if (a->radius > b->radius) return 0;

    return a->center_grid_id < b->center_grid_id;
}

static void swap_item(PromotionCandidate *a, PromotionCandidate *b) {
    PromotionCandidate t = *a;
    *a = *b;
    *b = t;
}

int heap_init(PromotionHeap *heap, int initial_capacity) {
    if (heap == NULL || initial_capacity <= 0) {
        return -1;
    }

    heap->data = (PromotionCandidate *)malloc(sizeof(PromotionCandidate) * initial_capacity);
    if (heap->data == NULL) {
        return -1;
    }

    heap->size = 0;
    heap->capacity = initial_capacity;
    return 0;
}

void heap_free(PromotionHeap *heap) {
    if (heap == NULL) return;

    free(heap->data);
    heap->data = NULL;
    heap->size = 0;
    heap->capacity = 0;
}

int heap_is_empty(const PromotionHeap *heap) {
    if (heap == NULL) return 1;
    return heap->size == 0;
}

int heap_push(PromotionHeap *heap, PromotionCandidate item) {
    int i;
    PromotionCandidate *new_data;

    if (heap == NULL) return -1;

    if (heap->size >= heap->capacity) {
        int new_cap = heap->capacity * 2;
        if (new_cap < 4) new_cap = 4;

        new_data = (PromotionCandidate *)realloc(
            heap->data,
            sizeof(PromotionCandidate) * new_cap
        );
        if (new_data == NULL) {
            return -1;
        }

        heap->data = new_data;
        heap->capacity = new_cap;
    }

    i = heap->size;
    heap->data[i] = item;
    heap->size++;

    while (i > 0) {
        int parent = (i - 1) / 2;
        if (better(&heap->data[parent], &heap->data[i])) {
            break;
        }
        swap_item(&heap->data[parent], &heap->data[i]);
        i = parent;
    }

    return 0;
}

int heap_pop(PromotionHeap *heap, PromotionCandidate *out_top) {
    int i;

    if (heap == NULL || out_top == NULL || heap->size <= 0) {
        return -1;
    }

    *out_top = heap->data[0];
    heap->size--;

    if (heap->size == 0) {
        return 0;
    }

    heap->data[0] = heap->data[heap->size];

    i = 0;
    while (1) {
        int left = 2 * i + 1;
        int right = 2 * i + 2;
        int best_idx = i;

        if (left < heap->size && better(&heap->data[left], &heap->data[best_idx])) {
            best_idx = left;
        }
        if (right < heap->size && better(&heap->data[right], &heap->data[best_idx])) {
            best_idx = right;
        }

        if (best_idx == i) {
            break;
        }

        swap_item(&heap->data[i], &heap->data[best_idx]);
        i = best_idx;
    }

    return 0;
}

int heap_peek(const PromotionHeap *heap, PromotionCandidate *out_top) {
    if (heap == NULL || out_top == NULL || heap->size <= 0) {
        return -1;
    }

    *out_top = heap->data[0];
    return 0;
}
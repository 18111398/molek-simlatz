#ifndef MOLEKSIMLATZ_H
#define MOLEKSIMLATZ_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct moleksimlatz moleksimlatz;

moleksimlatz* moleksimlatz_create(const char* solution, size_t length);
void moleksimlatz_destroy(moleksimlatz* sim);

bool moleksimlatz_simulate(moleksimlatz* sim, uint32_t cycle_limit);

uint8_t moleksimlatz_get_puzzle_id(const moleksimlatz* sim);

uint64_t moleksimlatz_get_cycles(const moleksimlatz* sim);
uint8_t moleksimlatz_get_modules(const moleksimlatz* sim);
uint8_t moleksimlatz_get_symbols(const moleksimlatz* sim);
/* Returns an empty string when there is no error; valid until the next API call. */
const char* moleksimlatz_get_error(const moleksimlatz* sim);

#ifdef __cplusplus
}
#endif

#endif

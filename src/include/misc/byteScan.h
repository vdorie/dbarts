#ifndef MISC_BYTE_SCAN_H
#define MISC_BYTE_SCAN_H

#include <stdint.h> // uint8_t

#include <misc/stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

// how many entries past those it finds misc_findBytes may write
#define MISC_FIND_BYTES_SLACK 8

// Writes first + i to places for each i whose bytes[i] is one of the numWanted bytes at wanted, i
// ascending, and returns how many there are. places has room for them and MISC_FIND_BYTES_SLACK more.
// wanted holds one byte at least and no two the same, and each past the second adds to the time every
// byte takes.
misc_size_t misc_findBytes(const uint8_t* restrict bytes, misc_size_t length,
                           const uint8_t* restrict wanted, misc_size_t numWanted,
                           misc_index_t first, misc_index_t* restrict places);

#ifdef __cplusplus
}
#endif

#endif // MISC_BYTE_SCAN_H

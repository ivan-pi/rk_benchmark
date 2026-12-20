/* Count the malloc/calloc/realloc calls made by the whole program.
 *
 * Linux (glibc): defining these symbols in the executable overrides glibc's
 *   versions; the real allocator is reached through glibc's __libc_* functions.
 * macOS: build this file as a dylib and link it into the program. dyld then
 *   replaces every call to malloc etc. outside this dylib with the functions
 *   below (the "__DATA,__interpose" section). Calls made from inside the dylib
 *   are not replaced, so they reach the real allocator.
 */
#include <stddef.h>
#include <stdlib.h>

static long long count = 0;

long long malloc_count(void)
{
    return count;
}

#if defined(__APPLE__)

static void *counting_malloc(size_t size)
{
    count++;
    return malloc(size);
}

static void *counting_calloc(size_t nmemb, size_t size)
{
    count++;
    return calloc(nmemb, size);
}

static void *counting_realloc(void *ptr, size_t size)
{
    count++;
    return realloc(ptr, size);
}

#define INTERPOSE(replacement, replacee)                                     \
    __attribute__((used)) static const struct {                              \
        const void *r;                                                       \
        const void *e;                                                       \
    } interpose_##replacee __attribute__((section("__DATA,__interpose"))) = \
        { (const void *)&replacement, (const void *)&replacee };

INTERPOSE(counting_malloc, malloc)
INTERPOSE(counting_calloc, calloc)
INTERPOSE(counting_realloc, realloc)

#else /* glibc */

extern void *__libc_malloc(size_t size);
extern void *__libc_calloc(size_t nmemb, size_t size);
extern void *__libc_realloc(void *ptr, size_t size);

void *malloc(size_t size)
{
    count++;
    return __libc_malloc(size);
}

void *calloc(size_t nmemb, size_t size)
{
    count++;
    return __libc_calloc(nmemb, size);
}

void *realloc(void *ptr, size_t size)
{
    count++;
    return __libc_realloc(ptr, size);
}

#endif

#include "rng.h"

#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    // macOS et BSD : utiliser arc4random_buf
    #include <stdlib.h>
    int randombytes(void *buf, size_t n) {
        arc4random_buf(buf, n);
        return 0;
    }

#elif defined(__linux__)
    // Linux : essayer getrandom, fallback sur /dev/urandom
    #define _GNU_SOURCE
    #include <sys/random.h>
    #include <unistd.h>
    #include <fcntl.h>
    #include <errno.h>
    #include <string.h>
    #include <sys/types.h>
    #include <sys/stat.h>

    int randombytes(void *buf, size_t n) {
        ssize_t r;
        size_t offset = 0;

        while (offset < n) {
            r = getrandom((char *)buf + offset, n - offset, 0);
            if (r < 0) {
                if (errno == EINTR)
                    continue;
                // Fallback: open /dev/urandom
                int fd = open("/dev/urandom", O_RDONLY);
                if (fd < 0) return -1;
                while (offset < n) {
                    r = read(fd, (char *)buf + offset, n - offset);
                    if (r < 0) {
                        if (errno == EINTR) continue;
                        close(fd);
                        return -1;
                    }
                    offset += r;
                }
                close(fd);
                return 0;
            }
            offset += r;
        }
        return 0;
    }

#else
    #error "randombytes is not supported on this platform"
#endif
/* LD_PRELOAD shim: make copy_file_range() report ENOSYS.
 *
 * On the exbio NFS 4.2 mounts, copy_file_range() between /nfs/scratch and
 * /nfs/home becomes an async server-side COPY whose completion callback can be
 * lost; the caller then sleeps in handle_async_copy forever. Java's Files.copy
 * (Nextflow publishDir mode 'copy') uses it, so runs hang on "Waiting for file
 * transfers". JDK 21 resolves copy_file_range via dlsym and falls back to
 * sendfile() on ENOSYS, which is an ordinary client-side copy.
 *
 * Build: gcc -shared -fPIC -O2 -o nocopyoffload.so nocopyoffload.c
 */
#define _GNU_SOURCE
#include <errno.h>
#include <sys/types.h>

ssize_t copy_file_range(int fd_in, off_t *off_in, int fd_out, off_t *off_out,
                        size_t len, unsigned int flags)
{
    (void)fd_in; (void)off_in; (void)fd_out; (void)off_out; (void)len; (void)flags;
    errno = ENOSYS;
    return -1;
}

#ifndef MODULE_RT_RESPONSE_SHARED_MEMORY_H
#define MODULE_RT_RESPONSE_SHARED_MEMORY_H

#include "response_memory_image.h"
#include <string>

namespace ModuleRT
{
// POSIX names begin with one slash and contain no other slash. Publish never
// overwrites an existing name. Only advertise a name after publish returns.
// Successful payloads persist across producer exit until explicit unlink.
void response_shm_publish(const std::string& name, const ResponseMemoryImage& image);
ResponseMemoryImage response_shm_read(const std::string& name,
                                     const ResponseMemoryIdentity& expected);
ResponseMemoryImage response_shm_read(const std::string& name,
                                     const ResponseMemoryIdentity& expected,
                                     std::size_t max_bytes);
// Idempotent for an already absent object; other failures are reported.
void response_shm_unlink(const std::string& name);
}
#endif

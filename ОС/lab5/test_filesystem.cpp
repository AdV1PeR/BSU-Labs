#include "filesystem.hpp"

#include <cassert>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>

int main()
{
    MiniFilesystem filesystem(4, 5);
    assert(filesystem.create("alpha"));
    assert(!filesystem.create("alpha"));
    assert(!filesystem.create("../escape"));
    const std::string original("A\0BCDEFG", 8);
    assert(filesystem.write("alpha", original));
    assert(filesystem.free_blocks() == 3);
    std::string data;
    assert(filesystem.read("alpha", data));
    assert(data == original);

    assert(filesystem.copy("alpha", "copy"));
    assert(filesystem.read("copy", data) && data == original);
    assert(!filesystem.write("copy", std::string(24, 'x')));
    assert(filesystem.read("copy", data) && data == original);
    assert(filesystem.move("copy", "renamed"));
    assert(!filesystem.read("copy", data));
    assert(filesystem.read("renamed", data) && data == original);

    assert(filesystem.dump("test-filesystem.dump"));
    std::ifstream dump("test-filesystem.dump", std::ios::binary);
    const std::string dump_content((std::istreambuf_iterator<char>(dump)),
                                   std::istreambuf_iterator<char>());
    assert(dump_content.find("block-number list") != std::string::npos);
    assert(dump_content.find("blocks=[") != std::string::npos);
    assert(dump_content.find("\\x00") != std::string::npos);
    assert(filesystem.erase("alpha"));
    assert(filesystem.erase("renamed"));
    assert(filesystem.free_blocks() == 5);
    assert(!filesystem.erase("renamed"));
    std::remove("test-filesystem.dump");
    return 0;
}

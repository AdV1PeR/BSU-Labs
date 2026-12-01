#include "filesystem.hpp"

#include <iostream>
#include <string>
#include <vector>

int main()
{
    std::cout << "logical_blocks,inspected_disk_blocks,allocated_blocks\n";
    for (std::size_t logical_blocks = 10; logical_blocks <= 250;
         logical_blocks += 10) {
        MiniFilesystem filesystem(16, logical_blocks * 2);
        std::vector<std::string> names;
        names.reserve(logical_blocks * 2);
        bool valid = true;
        for (std::size_t i = 0; i < logical_blocks * 2; ++i) {
            const std::string name = "f" + std::to_string(i);
            if (!filesystem.create(name) || !filesystem.write(name, "x")) {
                valid = false;
                break;
            }
            names.push_back(name);
        }
        for (std::size_t i = 1; valid && i < names.size(); i += 2) {
            valid = filesystem.erase(names[i]);
        }
        const std::string target = "large";
        valid = valid && filesystem.create(target);
        filesystem.reset_statistics();
        valid = valid && filesystem.write(target, std::string(logical_blocks * 16, 'd'));
        if (!valid) {
            std::cerr << "Не удалось подготовить сценарий фрагментации\n";
            return 1;
        }
        std::cout << logical_blocks << ',' << filesystem.inspected_blocks() << ','
                  << filesystem.block_count() - filesystem.free_blocks() << '\n';
    }
    return 0;
}

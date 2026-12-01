#ifndef LAB5_FILESYSTEM_HPP
#define LAB5_FILESYSTEM_HPP

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <string>
#include <utility>
#include <vector>

class MiniFilesystem {
public:
    MiniFilesystem(std::size_t block_size, std::size_t block_count)
        : block_size_(block_size), blocks_(block_count, std::vector<unsigned char>(block_size)),
          allocated_(block_count, false)
    {
    }

    bool create(const std::string &name)
    {
        if (!valid_name(name) || find_file(name) != files_.size()) {
            return false;
        }
        files_.push_back(File{name, 0, {}});
        return true;
    }

    bool erase(const std::string &name)
    {
        const std::size_t index = find_file(name);
        if (index == files_.size()) {
            return false;
        }
        release_blocks(files_[index].blocks);
        files_.erase(files_.begin() + static_cast<std::ptrdiff_t>(index));
        return true;
    }

    bool write(const std::string &name, const std::string &content)
    {
        const std::size_t index = find_file(name);
        if (index == files_.size()) {
            return false;
        }
        const std::size_t needed =
            content.empty() ? 0 : 1 + (content.size() - 1) / block_size_;
        const File &file = files_[index];
        std::vector<std::size_t> chosen;
        chosen.reserve(needed);
        for (std::size_t block = 0; block < blocks_.size() && chosen.size() < needed; ++block) {
            ++inspected_blocks_;
            if (!allocated_[block] ||
                std::find(file.blocks.begin(), file.blocks.end(), block) != file.blocks.end()) {
                chosen.push_back(block);
            }
        }
        if (chosen.size() != needed) {
            return false;
        }

        for (std::size_t old_block : file.blocks) {
            if (std::find(chosen.begin(), chosen.end(), old_block) == chosen.end()) {
                allocated_[old_block] = false;
                std::fill(blocks_[old_block].begin(), blocks_[old_block].end(), 0);
            }
        }
        for (std::size_t block : chosen) {
            allocated_[block] = true;
            std::fill(blocks_[block].begin(), blocks_[block].end(), 0);
        }
        std::size_t copied = 0;
        for (std::size_t block : chosen) {
            const std::size_t amount = std::min(block_size_, content.size() - copied);
            std::copy_n(reinterpret_cast<const unsigned char *>(content.data() + copied),
                        amount, blocks_[block].begin());
            copied += amount;
        }
        files_[index].size = content.size();
        files_[index].blocks = std::move(chosen);
        return true;
    }

    bool read(const std::string &name, std::string &content) const
    {
        const std::size_t index = find_file(name);
        if (index == files_.size()) {
            return false;
        }
        const File &file = files_[index];
        content.clear();
        content.reserve(file.size);
        for (std::size_t block : file.blocks) {
            const std::size_t amount = std::min(block_size_, file.size - content.size());
            content.append(reinterpret_cast<const char *>(blocks_[block].data()), amount);
        }
        return content.size() == file.size;
    }

    bool copy(const std::string &source, const std::string &destination)
    {
        std::string content;
        if (!valid_name(destination) || find_file(destination) != files_.size() ||
            !read(source, content) || !create(destination)) {
            return false;
        }
        if (!write(destination, content)) {
            (void)erase(destination);
            return false;
        }
        return true;
    }

    bool move(const std::string &source, const std::string &destination)
    {
        const std::size_t index = find_file(source);
        if (index == files_.size() || !valid_name(destination) ||
            (source != destination && find_file(destination) != files_.size())) {
            return false;
        }
        files_[index].name = destination;
        return true;
    }

    bool dump(const std::string &path) const
    {
        std::ofstream output(path, std::ios::binary | std::ios::trunc);
        if (!output) {
            return false;
        }
        output << "Filesystem: flat directory; allocation: explicit block-number list\n"
               << "block_size=" << block_size_ << " block_count=" << blocks_.size()
               << " free_blocks=" << free_blocks() << '\n';
        for (const File &file : files_) {
            output << "FILE " << std::quoted(file.name) << " size=" << file.size
                   << " blocks=[";
            for (std::size_t i = 0; i < file.blocks.size(); ++i) {
                if (i != 0) {
                    output << ',';
                }
                output << file.blocks[i];
            }
            output << "] content=\"";
            std::string content;
            if (!read(file.name, content)) {
                return false;
            }
            for (unsigned char byte : content) {
                switch (byte) {
                case '\\': output << "\\\\"; break;
                case '"': output << "\\\""; break;
                case '\n': output << "\\n"; break;
                case '\r': output << "\\r"; break;
                case '\t': output << "\\t"; break;
                default:
                    if (byte >= 32 && byte <= 126) {
                        output << static_cast<char>(byte);
                    } else {
                        output << "\\x" << std::hex << std::setw(2) << std::setfill('0')
                               << static_cast<unsigned>(byte) << std::dec << std::setfill(' ');
                    }
                }
            }
            output << "\"\n";
        }
        output.flush();
        return static_cast<bool>(output);
    }

    std::size_t free_blocks() const
    {
        return static_cast<std::size_t>(
            std::count(allocated_.begin(), allocated_.end(), false));
    }

    std::size_t file_count() const { return files_.size(); }
    std::size_t block_count() const { return blocks_.size(); }
    std::size_t block_size() const { return block_size_; }
    std::size_t inspected_blocks() const { return inspected_blocks_; }
    void reset_statistics() { inspected_blocks_ = 0; }

private:
    struct File {
        std::string name;
        std::size_t size;
        std::vector<std::size_t> blocks;
    };

    bool valid_name(const std::string &name) const
    {
        return !name.empty() && name != "." && name != ".." &&
               name.find('/') == std::string::npos &&
               name.find('\\') == std::string::npos;
    }

    std::size_t find_file(const std::string &name) const
    {
        for (std::size_t i = 0; i < files_.size(); ++i) {
            if (files_[i].name == name) {
                return i;
            }
        }
        return files_.size();
    }

    void release_blocks(const std::vector<std::size_t> &blocks)
    {
        for (std::size_t block : blocks) {
            allocated_[block] = false;
            std::fill(this->blocks_[block].begin(), this->blocks_[block].end(), 0);
        }
    }

    std::size_t block_size_;
    std::vector<std::vector<unsigned char>> blocks_;
    std::vector<bool> allocated_;
    std::vector<File> files_;
    std::size_t inspected_blocks_ = 0;
};

#endif

#include "bign.hpp"
#include "belt_hash.h"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

const char *kDefaultDir = "signed";

void print_usage()
{
    std::cout
        << "Лабораторная работа 7. ЭЦП по СТБ 34.101.45 (Bign, схема Шнорра)\n"
        << "Использование:\n"
        << "  lab7 keygen [--out DIR]                  — сгенерировать ключи\n"
        << "  lab7 sign --file FILE [--out DIR]        — подписать файл\n"
        << "  lab7 sign --text TEXT [--out DIR]        — подписать строку\n"
        << "  lab7 verify --file FILE [--sig SIG]      — проверить подпись файла\n"
        << "  lab7 verify --text TEXT --sig SIG        — проверить подпись строки\n"
        << "  lab7 demo [--out DIR]                    — демонстрация работы\n"
        << "  lab7 selftest                            — тест примера Г.1 СТБ\n"
        << "  lab7 help                                — эта справка\n"
        << "\n"
        << "По умолчанию каталог ключей и подписей: " << kDefaultDir << "\n";
}

bool read_file(const std::string &path, std::vector<std::uint8_t> &data)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        return false;
    }
    data.assign(std::istreambuf_iterator<char>(in),
                std::istreambuf_iterator<char>());
    return true;
}

bool write_file(const std::string &path, const void *data, std::size_t len)
{
    std::ofstream out(path, std::ios::binary);
    if (!out) {
        return false;
    }
    out.write(static_cast<const char *>(data), static_cast<std::streamsize>(len));
    return static_cast<bool>(out);
}

bool write_text(const std::string &path, const std::string &text)
{
    std::ofstream out(path);
    if (!out) {
        return false;
    }
    out << text;
    return static_cast<bool>(out);
}

std::string read_text(const std::string &path)
{
    std::ifstream in(path);
    if (!in) {
        return std::string();
    }
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::vector<std::string> split_lines(const std::string &text)
{
    std::vector<std::string> lines;
    std::istringstream ss(text);
    std::string line;
    while (std::getline(ss, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (!line.empty()) {
            lines.push_back(line);
        }
    }
    return lines;
}

std::string hash_hex(const std::uint8_t *message, std::size_t len)
{
    std::uint8_t digest[32];
    bign::Bign::hash_message(message, len, digest);
    bign::U256 value = bign::U256::from_bytes(digest, sizeof(digest));
    return value.to_hex();
}

bool load_keys(const fs::path &dir, bign::PrivateKey &sk, bign::PublicKey &pk)
{
    auto priv_lines = split_lines(read_text((dir / "private.key").string()));
    auto pub_lines = split_lines(read_text((dir / "public.key").string()));
    if (priv_lines.size() < 1u || pub_lines.size() < 2u) {
        std::cerr << "Ошибка: не найдены ключи в каталоге " << dir
                  << " (сначала выполните keygen)\n";
        return false;
    }
    if (!bign::PrivateKey::from_hex(priv_lines[0], sk) ||
        !bign::PublicKey::from_hex(pub_lines[0], pub_lines[1], pk)) {
        std::cerr << "Ошибка: не удалось прочитать ключи\n";
        return false;
    }
    return true;
}

bool save_keys(const fs::path &dir, const bign::PrivateKey &sk,
               const bign::PublicKey &pk)
{
    if (!write_text((dir / "private.key").string(), sk.to_hex() + "\n") ||
        !write_text((dir / "public.key").string(), pk.to_hex() + "\n")) {
        std::cerr << "Ошибка: не удалось сохранить ключи в " << dir << "\n";
        return false;
    }
    return true;
}

void print_result(const std::string &message, const bign::PublicKey &pk,
                  const bign::Signature &sig, bool valid)
{
    std::cout << "Сообщение:      \"" << message << "\"\n";
    std::cout << "Хеш сообщения:  "
              << hash_hex(reinterpret_cast<const std::uint8_t *>(message.data()),
                          message.size())
              << "\n";
    std::cout << "Открытый ключ:\n"
              << "  X = " << pk.x.to_hex() << "\n"
              << "  Y = " << pk.y.to_hex() << "\n";
    std::cout << "Подпись:\n"
              << "  r = " << sig.r.to_hex() << "\n"
              << "  s = " << sig.s.to_hex() << "\n";
    std::cout << "Проверка:       "
              << (valid ? "Signature valid" : "Signature invalid") << "\n";



}

int cmd_keygen(const fs::path &dir)
{
    bign::Curve curve;
    bign::Bign bign(curve);
    bign::PrivateKey sk;
    bign::PublicKey pk;

    fs::create_directories(dir);
    if (!bign.generate_keypair(sk, pk) || !save_keys(dir, sk, pk)) {
        std::cerr << "Ошибка генерации ключевой пары\n";
        return 1;
    }

    std::cout << "Ключевая пара сгенерирована (bign-curve128v1)\n";
    std::cout << "Закрытый ключ d = " << sk.to_hex() << "\n";
    std::cout << "Открытый ключ:\n  X = " << pk.x.to_hex()
              << "\n  Y = " << pk.y.to_hex() << "\n";
    std::cout << "Файлы: " << (dir / "private.key").string() << ", "
              << (dir / "public.key").string() << "\n";
    return 0;
}

int cmd_sign(const fs::path &dir, const std::string &text, bool from_file,
             const std::string &path)
{
    std::vector<std::uint8_t> data;
    std::string name;

    if (from_file) {
        if (!read_file(path, data)) {
            std::cerr << "Ошибка: не удалось прочитать файл " << path << "\n";
            return 1;
        }
        name = fs::path(path).filename().string();
    } else {
        data.assign(text.begin(), text.end());
        name = "message.txt";
    }

    bign::Curve curve;
    bign::Bign bign(curve);
    bign::PrivateKey sk;
    bign::PublicKey pk;
    if (!load_keys(dir, sk, pk)) {
        return 1;
    }

    bign::Signature sig;
    if (!bign.sign(sk, data.data(), data.size(), sig)) {
        std::cerr << "Ошибка формирования подписи\n";
        return 1;
    }
    bool valid = bign.verify(pk, data.data(), data.size(), sig);

    std::string message(data.begin(), data.end());
    print_result(message, pk, sig, valid);

    fs::create_directories(dir);
    fs::path signed_path = dir / (name + ".signed");
    fs::path sig_path = dir / (name + ".sig");
    bool ok = write_file(signed_path.string(), data.data(), data.size()) &&
              write_text(sig_path.string(), sig.to_hex() + "\n");
    if (!ok) {
        std::cerr << "Ошибка: не удалось сохранить подписанные данные\n";
        return 1;
    }
    std::cout << "Сохранено:      " << signed_path.string() << ", "
              << sig_path.string() << "\n";
    return valid ? 0 : 2;
}

int cmd_verify(const fs::path &dir, const std::string &text, bool from_file,
               const std::string &path, const std::string &sig_path)
{
    std::vector<std::uint8_t> data;
    std::string name;

    if (from_file) {
        if (!read_file(path, data)) {
            std::cerr << "Ошибка: не удалось прочитать файл " << path << "\n";
            return 1;
        }
        name = fs::path(path).filename().string();
    } else {
        data.assign(text.begin(), text.end());
        name = "message.txt";
    }

    std::string sig_file = sig_path;
    if (sig_file.empty()) {
        sig_file = (dir / (name + ".sig")).string();
        if (!fs::exists(sig_file) && name.size() > 7u &&
            name.compare(name.size() - 7u, 7u, ".signed") == 0) {
            sig_file = (dir / (name.substr(0u, name.size() - 7u) + ".sig")).string();
        }
    }
    auto lines = split_lines(read_text(sig_file));
    if (lines.size() < 2u) {
        std::cerr << "Ошибка: не найдена подпись " << sig_file << "\n";
        return 1;
    }

    bign::Curve curve;
    bign::Bign bign(curve);
    bign::PrivateKey sk;
    bign::PublicKey pk;
    if (!load_keys(dir, sk, pk)) {
        return 1;
    }

    bign::Signature sig;
    sig.r = bign::U256::from_hex(lines[0]);
    sig.s = bign::U256::from_hex(lines[1]);

    bool valid = bign.verify(pk, data.data(), data.size(), sig);
    std::string message(data.begin(), data.end());
    print_result(message, pk, sig, valid);
    return valid ? 0 : 2;
}

int cmd_selftest()
{
    /* Тестовый пример Г.1 СТБ 34.101.45: ключи в примере записаны
       в порядке little-endian, поэтому байты hex-строки переворачиваются. */
    auto decode_le = [](const std::string &hex) {
        auto lines = split_lines(hex);
        std::string joined;
        for (const auto &line : lines) {
            joined += line;
        }
        std::vector<std::uint8_t> bytes;
        for (std::size_t i = 0u; i + 1u < joined.size(); i += 2u) {
            bytes.push_back(static_cast<std::uint8_t>(
                std::stoul(joined.substr(i, 2u), nullptr, 16)));
        }
        std::reverse(bytes.begin(), bytes.end());
        return bign::U256::from_bytes(bytes.data(), bytes.size());
    };

    bign::Curve curve;
    bign::U256 d = decode_le(
        "1F66B5B84B7339674533F0329C74F218"
        "34281FED0732429E0C79235FC273E269");
    bign::U256 exp_x = decode_le(
        "BD1A5650179D79E03FCEE49D4C2BD5DD"
        "F54CE46D0CF11E4FF87BF7A890857FD0");
    bign::U256 exp_y = decode_le(
        "7AC6A60361E8C8173491686D461B2826"
        "190C2EDA5909054A9AB84D2AB9D99A90");

    bign::Point y = curve.to_affine(curve.mul(curve.base(), d));
    bool ok = !y.is_infinite() && y.x == exp_x && y.y == exp_y;
    std::cout << "Тест Г.1 СТБ 34.101.45 (Y = dG): "
              << (ok ? "пройден" : "не пройден") << "\n";
    std::cout << "  X = " << y.x.to_hex() << "\n";
    std::cout << "  Y = " << y.y.to_hex() << "\n";
    return ok ? 0 : 1;
}

int cmd_demo(const fs::path &dir)
{
    const std::string message = "hello, Bign!";
    const std::uint8_t *data =
        reinterpret_cast<const std::uint8_t *>(message.data());

    bign::Curve curve;
    bign::Bign bign(curve);
    bign::PrivateKey sk;
    bign::PublicKey pk;
    bign::Signature sig;

    std::cout << "=== Демонстрация ЭЦП (СТБ 34.101.45, bign-curve128v1) ===\n";
    if (!bign.generate_keypair(sk, pk)) {
        std::cerr << "Ошибка генерации ключей\n";
        return 1;
    }
    if (!bign.sign(sk, data, message.size(), sig)) {
        std::cerr << "Ошибка подписи\n";
        return 1;
    }
    bool valid = bign.verify(pk, data, message.size(), sig);
    print_result(message, pk, sig, valid);

    fs::create_directories(dir);
    save_keys(dir, sk, pk);
    write_file((dir / "message.txt.signed").string(), data, message.size());
    write_text((dir / "message.txt.sig").string(), sig.to_hex() + "\n");
    std::cout << "Сохранено:      " << (dir / "message.txt.signed").string()
              << ", " << (dir / "message.txt.sig").string() << "\n";

    auto tampered = std::vector<std::uint8_t>(data, data + message.size());
    tampered[0] ^= 0x01u;
    bool after = bign.verify(pk, tampered.data(), tampered.size(), sig);
    std::cout << "Изменённое сообщение: "
              << (after ? "Signature valid" : "Signature invalid") << "\n";
    return valid ? 0 : 2;
}

} // namespace

int main(int argc, char **argv)
{
    if (argc < 2) {
        print_usage();
        return 1;
    }

    std::string command = argv[1];
    if (command == "help" || command == "--help" || command == "-h") {
        print_usage();
        return 0;
    }

    fs::path dir = kDefaultDir;
    std::string text;
    std::string file;
    std::string sig_path;
    bool have_text = false;
    bool have_file = false;

    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        auto next = [&](const char *name) -> std::string {
            if (i + 1 >= argc) {
                std::cerr << "Ошибка: после " << name << " нужен аргумент\n";
                std::exit(1);
            }
            return argv[++i];
        };
        if (arg == "--out") {
            dir = next("--out");
        } else if (arg == "--text") {
            text = next("--text");
            have_text = true;
        } else if (arg == "--file") {
            file = next("--file");
            have_file = true;
        } else if (arg == "--sig") {
            sig_path = next("--sig");
        } else {
            std::cerr << "Неизвестный аргумент: " << arg << "\n";
            print_usage();
            return 1;
        }
    }

    if (command == "keygen") {
        return cmd_keygen(dir);
    }
    if (command == "demo") {
        return cmd_demo(dir);
    }
    if (command == "selftest") {
        return cmd_selftest();
    }
    if (command == "sign") {
        if (have_file == have_text) {
            std::cerr << "Укажите ровно один источник: --file или --text\n";
            return 1;
        }
        return cmd_sign(dir, text, have_file, file);
    }
    if (command == "verify") {
        if (have_file == have_text) {
            std::cerr << "Укажите ровно один источник: --file или --text\n";
            return 1;
        }
        return cmd_verify(dir, text, have_file, file, sig_path);
    }

    std::cerr << "Неизвестная команда: " << command << "\n";
    print_usage();
    return 1;
}

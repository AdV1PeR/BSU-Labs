#include "filesystem.hpp"

#include <iostream>
#include <string>

int main()
{
    MiniFilesystem filesystem(64, 128);
    for (;;) {
        std::cout << "\nФайловая система: 1 создать, 2 удалить, 3 записать, "
                     "4 прочитать, 5 копировать, 6 переместить/переименовать, "
                     "7 дамп, 0 выход\n> ";
        int choice;
        if (!(std::cin >> choice)) {
            return 0;
        }
        if (choice == 0) {
            return 0;
        }
        std::string first;
        std::string second;
        std::string content;
        switch (choice) {
        case 1:
            std::cout << "Имя файла: ";
            std::cin >> first;
            std::cout << (filesystem.create(first) ? "Файл создан.\n" :
                                                     "Имя занято или недопустимо.\n");
            break;
        case 2:
            std::cout << "Имя файла: ";
            std::cin >> first;
            std::cout << (filesystem.erase(first) ? "Файл удалён.\n" :
                                                   "Файл не найден.\n");
            break;
        case 3:
            std::cout << "Имя файла: ";
            std::cin >> first;
            std::cout << "Содержимое (строка): ";
            std::getline(std::cin >> std::ws, content);
            std::cout << (filesystem.write(first, content) ? "Записано.\n" :
                                                              "Файл не найден или нет места.\n");
            break;
        case 4:
            std::cout << "Имя файла: ";
            std::cin >> first;
            if (filesystem.read(first, content)) {
                std::cout << "Содержимое: " << content << '\n';
            } else {
                std::cout << "Файл не найден.\n";
            }
            break;
        case 5:
            std::cout << "Исходное и новое имя: ";
            std::cin >> first >> second;
            std::cout << (filesystem.copy(first, second) ? "Файл скопирован.\n" :
                                                           "Копирование невозможно.\n");
            break;
        case 6:
            std::cout << "Текущее и новое имя: ";
            std::cin >> first >> second;
            std::cout << (filesystem.move(first, second) ? "Файл перемещён.\n" :
                                                           "Переименование невозможно.\n");
            break;
        case 7:
            if (filesystem.dump("filesystem.dump")) {
                std::cout << "Дамп записан в filesystem.dump; файлов: "
                          << filesystem.file_count() << ", свободно блоков: "
                          << filesystem.free_blocks() << '\n';
            } else {
                std::cerr << "Не удалось записать дамп.\n";
                return 1;
            }
            break;
        default:
            std::cout << "Неизвестная команда.\n";
            break;
        }
    }
}

#ifndef CIPHERS_H
#define CIPHERS_H

#include <stddef.h>
#include <stdint.h>

/**
 * caesar_encrypt
 * Шифрует входной текст с помощью шифра Цезаря.
 * @param plaintext - указатель на исходный текст (строка с нуль-терминатором)
 * @param ciphertext - буфер не меньше strlen(plaintext) + 1 байт
 * @param key - числовой сдвиг (ключ)
 * @return 0 при успешном шифровании, 1 при ошибке
 */
int caesar_encrypt(const char* plaintext, char* ciphertext, int key);

/**
 * caesar_decrypt
 * Дешифрует текст, зашифрованный шифром Цезаря.
 * @param ciphertext - указатель на зашифрованный текст
 * @param plaintext - буфер не меньше strlen(ciphertext) + 1 байт
 * @param key - числовой сдвиг (ключ)
 * @return 0 при успешном дешифровании, 1 при ошибке
 */
int caesar_decrypt(const char* ciphertext, char* plaintext, int key);

/**
 * vigenere_encrypt
 * Шифрует входной текст с помощью шифра Виженера.
 * @param plaintext - указатель на исходный текст
 * @param ciphertext - буфер не меньше strlen(plaintext) + 1 байт
 * @param key - строковый ключ (последовательность букв)
 * @return 0 при успешном шифровании, 1 при ошибке
 */
int vigenere_encrypt(const char* plaintext, char* ciphertext, const char* key);

/**
 * vigenere_decrypt
 * Дешифрует текст, зашифрованный шифром Виженера.
 * @param ciphertext - указатель на зашифрованный текст
 * @param plaintext - буфер не меньше strlen(ciphertext) + 1 байт
 * @param key - строковый ключ
 * @return 0 при успешном дешифровании, 1 при ошибке
 */
int vigenere_decrypt(const char* ciphertext, char* plaintext, const char* key);

/*
 * Capacity-aware variants. Text and key must be valid UTF-8. Supported
 * alphabets are Latin A-Z/a-z and Russian А-Я/а-я including Ё/ё. All other
 * valid Unicode characters are copied unchanged. The output buffer must not
 * overlap the input except when both pointers are identical.
 */
int caesar_encrypt_sized(const char* plaintext, char* ciphertext,
                         size_t ciphertext_size, int key);
int caesar_decrypt_sized(const char* ciphertext, char* plaintext,
                         size_t plaintext_size, int key);
int vigenere_encrypt_sized(const char* plaintext, char* ciphertext,
                           size_t ciphertext_size, const char* key);
int vigenere_decrypt_sized(const char* ciphertext, char* plaintext,
                           size_t plaintext_size, const char* key);

#endif /* CIPHERS_H */

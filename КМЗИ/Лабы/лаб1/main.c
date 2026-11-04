#include "cipher.h"

#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    char *data;
    size_t length;
    size_t capacity;
} TextBuffer;

static void text_buffer_free(TextBuffer *buffer)
{
    if (buffer != NULL) {
        free(buffer->data);
        buffer->data = NULL;
        buffer->length = 0u;
        buffer->capacity = 0u;
    }
}

static int text_buffer_append(TextBuffer *buffer, int character)
{
    size_t new_capacity;
    char *new_data;

    if (buffer->length > SIZE_MAX - 2u) {
        return 0;
    }
    if (buffer->length + 1u >= buffer->capacity) {
        new_capacity = buffer->capacity == 0u ? 128u : buffer->capacity * 2u;
        if (new_capacity < buffer->capacity ||
            new_capacity <= buffer->length + 1u) {
            new_capacity = buffer->length + 2u;
        }
        new_data = (char *)realloc(buffer->data, new_capacity);
        if (new_data == NULL) {
            return 0;
        }
        buffer->data = new_data;
        buffer->capacity = new_capacity;
    }

    buffer->data[buffer->length++] = (char)character;
    buffer->data[buffer->length] = '\0';
    return 1;
}

static char *read_line(const char *prompt)
{
    TextBuffer buffer = {NULL, 0u, 0u};
    int character;
    int contains_nul = 0;

    if (prompt != NULL) {
        fputs(prompt, stdout);
        fflush(stdout);
    }

    while ((character = getchar()) != '\n' && character != EOF) {
        if (character == '\0') {
            contains_nul = 1;
            continue;
        }
        if (!text_buffer_append(&buffer, character)) {
            text_buffer_free(&buffer);
            fputs("Error: not enough memory to read input.\n", stderr);
            return NULL;
        }
    }
    if (character == EOF && ferror(stdin)) {
        text_buffer_free(&buffer);
        fputs("Error: failed to read from standard input.\n", stderr);
        return NULL;
    }
    if (contains_nul) {
        text_buffer_free(&buffer);
        fputs("Error: input contains a NUL byte, not UTF-8 text.\n", stderr);
        return NULL;
    }
    if (character == EOF && buffer.length == 0u) {
        text_buffer_free(&buffer);
        return NULL;
    }
    if (buffer.data == NULL && !text_buffer_append(&buffer, '\0')) {
        fputs("Error: not enough memory to read input.\n", stderr);
        return NULL;
    }
    if (buffer.length > 0u && buffer.data[buffer.length - 1u] == '\0') {
        --buffer.length;
    }
    return buffer.data;
}

static int read_integer(const char *prompt, int *value)
{
    char *line;
    char *end = NULL;
    long parsed;

    if (value == NULL) {
        return 0;
    }
    line = read_line(prompt);
    if (line == NULL) {
        return 0;
    }

    errno = 0;
    parsed = strtol(line, &end, 10);
    while (end != NULL && (*end == ' ' || *end == '\t' || *end == '\r')) {
        ++end;
    }
    if (errno != 0 || end == line || end == NULL || *end != '\0' ||
        parsed < INT_MIN || parsed > INT_MAX) {
        free(line);
        return 0;
    }

    *value = (int)parsed;
    free(line);
    return 1;
}

static char *read_file(const char *path)
{
    FILE *file;
    TextBuffer buffer = {NULL, 0u, 0u};
    int character;

    file = fopen(path, "rb");
    if (file == NULL) {
        perror("Error: cannot open input file");
        return NULL;
    }
    while ((character = fgetc(file)) != EOF) {
        if (character == '\0') {
            fputs("Error: input file contains a NUL byte, not UTF-8 text.\n",
                  stderr);
            text_buffer_free(&buffer);
            fclose(file);
            return NULL;
        }
        if (!text_buffer_append(&buffer, character)) {
            fputs("Error: not enough memory to read input file.\n", stderr);
            text_buffer_free(&buffer);
            fclose(file);
            return NULL;
        }
    }
    if (ferror(file)) {
        perror("Error: failed to read input file");
        text_buffer_free(&buffer);
        fclose(file);
        return NULL;
    }
    if (fclose(file) != 0) {
        perror("Error: failed to close input file");
        text_buffer_free(&buffer);
        return NULL;
    }
    if (buffer.data == NULL && !text_buffer_append(&buffer, '\0')) {
        fputs("Error: not enough memory to read input file.\n", stderr);
        return NULL;
    }
    if (buffer.length > 0u && buffer.data[buffer.length - 1u] == '\0') {
        --buffer.length;
    }
    return buffer.data;
}

static char *read_text(void)
{
    int source;
    char *path;
    char *text;

    puts("Input source:");
    puts("1. Console (one line)");
    puts("2. UTF-8 text file");
    if (!read_integer("Select source: ", &source)) {
        fputs("Error: invalid input source.\n", stderr);
        return NULL;
    }
    if (source == 1) {
        return read_line("Text: ");
    }
    if (source != 2) {
        fputs("Error: input source must be 1 or 2.\n", stderr);
        return NULL;
    }

    path = read_line("Input file path: ");
    if (path == NULL) {
        fputs("Error: failed to read input file path.\n", stderr);
        return NULL;
    }
    text = read_file(path);
    free(path);
    return text;
}

static int write_result(const char *result)
{
    int destination;
    char *path;
    FILE *file;
    size_t length;

    puts("Output destination:");
    puts("1. Console");
    puts("2. UTF-8 text file");
    if (!read_integer("Select destination: ", &destination)) {
        fputs("Error: invalid output destination.\n", stderr);
        return 0;
    }
    if (destination == 1) {
        printf("Result: %s\n", result);
        return 1;
    }
    if (destination != 2) {
        fputs("Error: output destination must be 1 or 2.\n", stderr);
        return 0;
    }

    path = read_line("Output file path: ");
    if (path == NULL) {
        fputs("Error: failed to read output file path.\n", stderr);
        return 0;
    }
    file = fopen(path, "wb");
    free(path);
    if (file == NULL) {
        perror("Error: cannot open output file");
        return 0;
    }

    length = strlen(result);
    if (fwrite(result, 1u, length, file) != length) {
        perror("Error: failed to write output file");
        fclose(file);
        return 0;
    }
    if (fclose(file) != 0) {
        perror("Error: failed to close output file");
        return 0;
    }
    puts("Result written to file.");
    return 1;
}

static int transform(int choice, const char *input, char *output,
                     size_t output_size)
{
    int shift;
    char *key;
    int result;

    if (choice == 1 || choice == 2) {
        if (!read_integer("Shift: ", &shift)) {
            fputs("Error: shift must be a valid integer.\n", stderr);
            return 0;
        }
        if (choice == 1) {
            result = caesar_encrypt_sized(input, output, output_size, shift);
        } else {
            result = caesar_decrypt_sized(input, output, output_size, shift);
        }
    } else {
        key = read_line("Key (Latin or Russian letters): ");
        if (key == NULL) {
            fputs("Error: failed to read key.\n", stderr);
            return 0;
        }
        if (choice == 3) {
            result = vigenere_encrypt_sized(input, output, output_size, key);
        } else {
            result = vigenere_decrypt_sized(input, output, output_size, key);
        }
        free(key);
    }

    if (result != 0) {
        fputs("Error: invalid UTF-8, key, or output buffer.\n", stderr);
        return 0;
    }
    return 1;
}

int main(void)
{
    int choice;

    for (;;) {
        char *input;
        char *output;
        size_t output_size;

        puts("\nClassical substitution ciphers");
        puts("1. Caesar encrypt");
        puts("2. Caesar decrypt");
        puts("3. Vigenere encrypt");
        puts("4. Vigenere decrypt");
        puts("5. Exit");
        if (!read_integer("Select option: ", &choice)) {
            if (feof(stdin)) {
                return 0;
            }
            fputs("Error: enter an integer from 1 to 5.\n", stderr);
            continue;
        }
        if (choice == 5) {
            return 0;
        }
        if (choice < 1 || choice > 5) {
            fputs("Error: option must be from 1 to 5.\n", stderr);
            continue;
        }

        input = read_text();
        if (input == NULL) {
            if (feof(stdin)) {
                return 1;
            }
            continue;
        }
        output_size = strlen(input) + 1u;
        output = (char *)malloc(output_size);
        if (output == NULL) {
            fputs("Error: not enough memory for output.\n", stderr);
            free(input);
            continue;
        }

        if (transform(choice, input, output, output_size)) {
            (void)write_result(output);
        }

        free(output);
        free(input);
    }
}
